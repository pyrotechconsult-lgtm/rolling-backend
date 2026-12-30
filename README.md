# rolling-backend

FastAPI service and pure Python engine for a hot and cold flat-rolling digital twin. Offline simulation, replay and read-only analysis. It has no route to plant actuators.

```bash
python3.12 -m venv .venv && . .venv/bin/activate      # Windows: py -3.12 -m venv .venv ; .\.venv\Scripts\Activate.ps1
python -m pip install -r requirements-dev.txt
python -m pytest -q
python -m metaltwin --bench
ALLOWED_ORIGINS=http://localhost:5173 python -m uvicorn app.main:app --port 8000
# PowerShell: $env:ALLOWED_ORIGINS="http://localhost:5173"; python -m uvicorn app.main:app --port 8000
```
Render: `render.yaml` holds the settings. Set `ALLOWED_ORIGINS` to the exact frontend origin.

- `API.md`: public API and HTTP contract
- `docs/MODEL_REGISTER.md`: every equation, source and limit
- `docs/REFERENCES.md`: sources with DOIs and how each was checked
- `docs/TRACEABILITY.md`: A1 to A10 with tests and measured results
- `docs/GAP_REGISTER.md`: what is assumed until plant data arrive
- `metaltwin/plant.py`: unit library. Add a unit with one decorated function and it appears in the desk

Default data are synthetic. Results are not evidence of mill accuracy or savings.
Dependencies: FastAPI, Starlette, Uvicorn, Pydantic, NumPy, SciPy (MIT or BSD licences).
