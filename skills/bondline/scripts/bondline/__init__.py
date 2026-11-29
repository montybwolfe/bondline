"""bondline: consistent, coordinate-based structure and mechanism drawings.

Molecule coordinates are in bond lengths (BU). Everything renders at one fixed physical
scale set by Style.bond (pt per bond), so every figure drawn with the same Style matches.
"""
__version__ = "1.1.1"
from ._core import *  # noqa: F401,F403
from ._text import *  # noqa: F401,F403
from ._mol import *  # noqa: F401,F403
from ._smiles import *  # noqa: F401,F403
from ._chem import *  # noqa: F401,F403
from ._scene_build import _SceneBuild
from ._scene_arrows import _SceneArrows
from ._scene_finish import _SceneFinish, side_by_side  # noqa: F401 (public: the comparison helper)


class Scene(_SceneBuild, _SceneArrows, _SceneFinish):
    """A figure: structures, arrows, marks and text, laid out and drawn."""


def _share():                                     # one namespace across the package, as in a single module
    from . import _core, _text, _mol, _smiles, _chem, _scene_build, _scene_arrows, _scene_finish
    mods = (_core, _text, _mol, _smiles, _chem, _scene_build, _scene_arrows, _scene_finish)
    names = {k: v for k, v in globals().items() if not k.startswith("__")}
    for m in mods:
        for k, v in names.items(): vars(m).setdefault(k, v)
_share()
