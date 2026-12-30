"""metaltwin: offline rolling digital twin. Public API is __all__; see API.md."""
from .materials import Material, load_material, MATERIAL_LIBRARY
from .stages import RollingPass, CoolingSection, ProcessSequence
from .twin import DigitalTwin

__version__ = "2.0.0"
__all__ = ["Material", "RollingPass", "CoolingSection", "ProcessSequence", "DigitalTwin", "load_material", "MATERIAL_LIBRARY"]
