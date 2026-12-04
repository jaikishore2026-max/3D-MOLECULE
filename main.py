"""Molecular Studio API: FastAPI + RDKit.

Run from this directory:
    python -m pip install -r requirements.txt
    uvicorn main:app --reload
Then open http://localhost:8000
"""
import io
import math
import re
import zipfile
from pathlib import Path
from typing import Literal

import numpy as np
from fastapi import FastAPI, HTTPException
from fastapi.middleware.cors import CORSMiddleware
from fastapi.responses import FileResponse, Response
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel, Field
from rdkit import Chem, rdBase
from rdkit.Chem import AllChem, Descriptors, rdMolDescriptors
from rdkit.Geometry import Point3D

app = FastAPI(title="Molecular Studio API", version="1.0.0")
app.add_middleware(CORSMiddleware, allow_origins=["*"], allow_methods=["*"], allow_headers=["*"])

PRESETS = {
    "water": "O",
    "benzene": "c1ccccc1",
    "caffeine": "Cn1cnc2c1c(=O)n(C)c(=O)n2C",
    "aspirin": "CC(=O)Oc1ccccc1C(=O)O",
    "glucose": "OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O",
}
ELEMENT_NAMES = {
    "hydrogen": "H", "helium": "He", "carbon": "C", "nitrogen": "N", "oxygen": "O",
    "neon": "Ne", "sodium": "Na", "chlorine": "Cl", "argon": "Ar", "iron": "Fe",
    "copper": "Cu", "silver": "Ag", "gold": "Au",
}


class OptimizeRequest(BaseModel):
    query: str = Field(..., min_length=1, max_length=200)
    force_field: Literal["MMFF94", "UFF"] = "MMFF94"
    max_steps: int = Field(500, ge=1, le=5000)
    tolerance: float = Field(1e-6, gt=0, le=1e-2)


def build_molecule(query: str):
    """Resolve a preset, element name/symbol, or SMILES into a 3D molecule."""
    q = query.strip()
    key = q.lower()
    base = None
    if key in PRESETS:
        base = Chem.MolFromSmiles(PRESETS[key])
    elif key in ELEMENT_NAMES:
        base = Chem.MolFromSmiles(f"[{ELEMENT_NAMES[key]}]")
    if base is None:
        base = Chem.MolFromSmiles(q)
    if base is None and re.fullmatch(r"[A-Za-z]{1,2}", q):
        sym = q[0].upper() + q[1:].lower()
        try:
            Chem.GetPeriodicTable().GetAtomicNumber(sym)
            base = Chem.MolFromSmiles(f"[{sym}]")
        except Exception:
            base = None
    if base is None or base.GetNumAtoms() == 0:
        raise HTTPException(
            404,
            f"Could not resolve '{q}'. Try a preset, an element symbol, or a valid SMILES string.",
        )
    name = key if (key in PRESETS or key in ELEMENT_NAMES) else q

    mol = Chem.AddHs(base)
    if mol.GetNumAtoms() == 1:
        conf = Chem.Conformer(1)
        conf.SetAtomPosition(0, Point3D(0.0, 0.0, 0.0))
        mol.AddConformer(conf, assignId=True)
    elif AllChem.EmbedMolecule(mol, randomSeed=0xF00D) != 0:
        raise HTTPException(422, f"3D embedding failed for '{q}'.")
    return name, base, mol


def minimize(mol, force_field, max_steps, tol):
    """Minimize in place. Falls back to UFF when MMFF94 has no parameters."""
    init_pos = mol.GetConformer().GetPositions().copy()
    if mol.GetNumAtoms() == 1:
        return dict(ff_used="none (single atom)", e0=0.0, e1=0.0,
                    steps=[{"step": 0, "energy": 0.0}], converged=True,
                    rmsd=0.0, init_pos=init_pos)

    props = AllChem.MMFFGetMoleculeProperties(mol) if force_field == "MMFF94" else None
    if props is not None:
        ff, used = AllChem.MMFFGetMoleculeForceField(mol, props), "MMFF94"
    else:
        used = "UFF" if force_field == "UFF" else "UFF (MMFF94 unavailable, fallback)"
        ff = AllChem.UFFGetMoleculeForceField(mol)
    if ff is None:
        raise HTTPException(422, f"No {used} parameters available for this structure.")

    e0 = ff.CalcEnergy()
    steps = [{"step": 0, "energy": e0}]
    converged = False
    for s in range(1, max_steps + 1):
        rc = ff.Minimize(maxIts=1, energyTol=tol, forceTol=1e-4)
        steps.append({"step": s, "energy": ff.CalcEnergy()})
        if rc == 0:
            converged = True
            break
    pos = mol.GetConformer().GetPositions()
    rmsd = float(np.sqrt(np.mean(np.sum((pos - init_pos) ** 2, axis=1))))
    return dict(ff_used=used, e0=e0, e1=ff.CalcEnergy(), steps=steps,
                converged=converged, rmsd=rmsd, init_pos=init_pos)


def angle(p, a, b, c):
    v1, v2 = p[a] - p[b], p[c] - p[b]
    cosv = np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2) + 1e-12)
    return math.degrees(math.acos(float(np.clip(cosv, -1.0, 1.0))))


def dihedral(p, a, b, c, d):
    b0, b1, b2 = p[a] - p[b], p[c] - p[b], p[d] - p[c]
    b1n = b1 / (np.linalg.norm(b1) + 1e-12)
    v = b0 - np.dot(b0, b1n) * b1n
    w = b2 - np.dot(b2, b1n) * b1n
    return math.degrees(math.atan2(np.dot(np.cross(b1n, v), w), np.dot(v, w)))


def zmatrix(symbols, p, bonds):
    n = len(symbols)
    adj = {i: set() for i in range(n)}
    for a, b, _ in bonds:
        adj[a].add(b)
        adj[b].add(a)

    def label(i):
        return f"{symbols[i]}{i + 1}"

    def pick(cands, anchor):
        bonded = [c for c in cands if c in adj[anchor]]
        pool = bonded or cands
        return min(pool, key=lambda c: np.linalg.norm(p[c] - p[anchor]))

    lines = []
    for i in range(n):
        if i == 0:
            lines.append(label(0))
            continue
        earlier = list(range(i))
        r1 = pick(earlier, i)
        d = float(np.linalg.norm(p[i] - p[r1]))
        if i == 1:
            lines.append(f"{label(i)} {label(r1)} {d:.4f}")
            continue
        r2 = pick([c for c in earlier if c != r1], r1)
        a = angle(p, i, r1, r2)
        if i == 2:
            lines.append(f"{label(i)} {label(r1)} {d:.4f} {label(r2)} {a:.3f}")
            continue
        r3 = pick([c for c in earlier if c not in (r1, r2)], r1)
        t = dihedral(p, i, r1, r2, r3)
        lines.append(f"{label(i)} {label(r1)} {d:.4f} {label(r2)} {a:.3f} {label(r3)} {t:.3f}")
    return "\n".join(lines) + "\n"


def to_pdb(symbols, pos, bonds, title):
    lines = [f"HEADER    {title[:60]}"]
    for i, (sym, (x, y, z)) in enumerate(zip(symbols, pos)):
        name = (sym + str(i + 1))[:4]
        lines.append(
            f"HETATM{i + 1:5d} {name:<4s} UNL A   1    "
            f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {sym:>2s}"
        )
    nbrs = {i: [] for i in range(len(symbols))}
    for a, b, _ in bonds:
        nbrs[a].append(b)
        nbrs[b].append(a)
    for i in range(len(symbols)):
        ns = nbrs[i]
        for k in range(0, len(ns), 4):
            lines.append(f"CONECT{i + 1:5d}" + "".join(f"{j + 1:5d}" for j in ns[k:k + 4]))
    lines.append("END")
    return "\n".join(lines) + "\n"


def to_xyz(symbols, pos, comment):
    lines = [str(len(symbols)), comment]
    lines += [f"{sym:<2s} {x:12.6f} {y:12.6f} {z:12.6f}" for sym, (x, y, z) in zip(symbols, pos)]
    return "\n".join(lines) + "\n"


def to_out(meta, s, symbols, pos):
    head = [
        "=" * 66,
        " Molecular Studio 3D - Geometry Optimization Report",
        "=" * 66,
        f"Name             : {meta['name']}",
        f"SMILES           : {meta['smiles']}",
        f"InChIKey         : {meta['inchikey']}",
        f"Formula          : {meta['formula']}",
        f"Molecular weight : {meta['mw']:.4f} g/mol",
        f"Atoms / bonds    : {meta['n_atoms']} / {meta['n_bonds']} (hydrogens included)",
        f"Force field      : {s['ff_used']}",
        f"Max steps        : {s['max_steps']}   Tolerance: {s['tolerance']:g}",
        "",
        f"Initial energy   : {s['e0']:.6f} kcal/mol",
        f"Final energy     : {s['e1']:.6f} kcal/mol",
        f"Energy delta dE  : {s['delta_e']:.6f} kcal/mol",
        f"RMSD             : {s['rmsd']:.6f} Angstrom",
        f"Converged        : {'yes' if s['converged'] else 'no'} ({len(s['steps']) - 1} steps)",
        "",
        "Step log",
        "  step        energy (kcal/mol)",
    ]
    log = [f"{x['step']:6d}      {x['energy']:16.6f}" for x in s["steps"]]
    geo = ["", "Final geometry (Angstrom)", "  idx  el            x          y          z"]
    geo += [
        f"{i + 1:5d}  {sym:<2s}  {x:12.6f} {y:12.6f} {z:12.6f}"
        for i, (sym, (x, y, z)) in enumerate(zip(symbols, pos))
    ]
    return "\n".join(head + log + geo) + "\n"


def run_pipeline(req: OptimizeRequest):
    name, base, mol = build_molecule(req.query)
    opt = minimize(mol, req.force_field, req.max_steps, req.tolerance)

    symbols = [a.GetSymbol() for a in mol.GetAtoms()]
    pos = mol.GetConformer().GetPositions()
    init = opt["init_pos"]
    bonds = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx(), b.GetBondTypeAsDouble()) for b in mol.GetBonds()]

    meta = {
        "name": name,
        "smiles": Chem.MolToSmiles(base),
        "inchikey": Chem.MolToInchiKey(base) or "",
        "formula": rdMolDescriptors.CalcMolFormula(base),
        "mw": round(Descriptors.MolWt(base), 4),
        "n_atoms": len(symbols),
        "n_bonds": len(bonds),
    }
    summary = {
        "ff_used": opt["ff_used"],
        "e0": opt["e0"],
        "e1": opt["e1"],
        "delta_e": opt["e1"] - opt["e0"],
        "rmsd": opt["rmsd"],
        "converged": opt["converged"],
        "steps": opt["steps"],
        "max_steps": req.max_steps,
        "tolerance": req.tolerance,
    }
    stem = re.sub(r"[^A-Za-z0-9_-]+", "_", name).strip("_")[:40] or "molecule"
    files = {
        "out": {"filename": f"{stem}_optimized.out", "content": to_out(meta, summary, symbols, pos)},
        "pdb": {"filename": f"{stem}.pdb", "content": to_pdb(symbols, pos, bonds, f"{name} optimized")},
        "zmat": {"filename": f"{stem}.zmat", "content": zmatrix(symbols, pos, bonds)},
        "xyz": {
            "filename": f"{stem}.xyz",
            "content": to_xyz(symbols, pos, f"{name} optimized E={summary['e1']:.6f} kcal/mol"),
        },
        "mol": {"filename": f"{stem}.mol", "content": Chem.MolToMolBlock(mol)},
    }
    return {
        "meta": meta,
        "optimization": summary,
        "viewer": {
            "initial_pdb": to_pdb(symbols, init, bonds, f"{name} initial"),
            "optimized_pdb": to_pdb(symbols, pos, bonds, f"{name} optimized"),
        },
        "files": files,
    }


@app.get("/api/health")
def health():
    return {"status": "ok", "rdkit": rdBase.rdkitVersion}


@app.post("/api/optimize")
def optimize_endpoint(req: OptimizeRequest):
    return run_pipeline(req)


@app.post("/api/export/zip")
def export_zip(req: OptimizeRequest):
    result = run_pipeline(req)
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as z:
        for f in result["files"].values():
            z.writestr(f["filename"], f["content"])
    stem = result["files"]["pdb"]["filename"][:-4]
    return Response(
        buf.getvalue(),
        media_type="application/zip",
        headers={"Content-Disposition": f'attachment; filename="{stem}_formats.zip"'},
    )


ROOT = Path(__file__).resolve().parent
FRONTEND = ROOT / "netlify-site"
if FRONTEND.is_dir():
    app.mount("/", StaticFiles(directory=FRONTEND, html=True), name="frontend")
else:
    @app.get("/", include_in_schema=False)
    def serve_frontend():
        """Serve the checked-in static page when no separate frontend folder exists."""
        return FileResponse(ROOT / "index.html")
