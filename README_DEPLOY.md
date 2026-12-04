# Molecular Studio 3D — corrected deployment package

## Important: Netlify alone cannot run this Python/RDKit backend

This project has two parts:
- `netlify-site/` — static website. This is the folder to upload to Netlify.
- `main.py` + `requirements.txt` — Python FastAPI/RDKit backend. This must run on a Python host (the included `render.yaml` is configured for Render).

The complete ZIP contains both parts, but uploading the entire ZIP as a static Netlify site will NOT start the Python backend. Deploy the backend first, then point the Netlify frontend to it.

## 1. Deploy the backend (Render)

1. Extract this ZIP.
2. Put the extracted project in a GitHub repository (keep `main.py`, `requirements.txt`, and `render.yaml` at the repository root).
3. In Render, create a new **Blueprint** from that GitHub repository. Render reads `render.yaml` and installs the dependencies.
4. Wait for the service to finish deploying. Test `https://YOUR-BACKEND.onrender.com/api/health`. It should return JSON with `status: "ok"` and an RDKit version.
5. Copy the backend base URL (do not add `/api/health`).

## 2. Configure and deploy the frontend (Netlify)

1. Open `netlify-site/config.js`.
2. Replace the empty value with your backend URL, for example:
   `window.MOLECULAR_API_BASE = "https://YOUR-BACKEND.onrender.com";`
3. Save the file.
4. In Netlify, use **Add new site → Deploy manually** and drag the `netlify-site` folder (not the whole project ZIP).
5. Open the Netlify URL. The page should connect to the backend and automatically run the default Water example.

## 3. Run locally (optional)

From the extracted project directory:

```bash
python -m venv .venv
# Windows PowerShell:
.venv\\Scripts\\Activate.ps1
# macOS/Linux:
# source .venv/bin/activate
pip install -r requirements.txt
uvicorn main:app --reload
```

Open http://127.0.0.1:8000. The FastAPI server serves the frontend and API together locally.

## Features

- 3D molecular structure display using 3Dmol.js
- MMFF94 optimization with UFF fallback
- Initial and optimized geometry views
- Optimization metrics and energy progression
- `.out`, `.pdb`, `.zmat`, `.xyz`, and `.mol` output previews and individual downloads
- Download all five formats in one ZIP

## Notes

- Molecule input accepts the included presets, recognized element names/symbols, or valid SMILES. It is not a general chemical-name database/search engine.
- The 3Dmol.js viewer is loaded from its public CDN, so the browser needs internet access for the 3D viewer.
- On Render's free service tier, the backend may sleep when idle and the first request after inactivity can take longer.
