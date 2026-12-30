import os, sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1])); os.environ.setdefault("ALLOWED_ORIGINS", "https://desk.example")
import pytest
from metaltwin.recipe import HOT, COLD
@pytest.fixture(params=["hot", "cold"])
def recipe(request): return dict(HOT if request.param == "hot" else COLD)
