"""bondline: consistent, coordinate-based structure and mechanism drawings.

Molecule coordinates are in bond lengths (BU). Everything renders at one fixed physical
scale set by Style.bond (pt per bond), so every figure drawn with the same Style matches.
"""
__version__ = "1.2.12"
from ._core import *  # noqa: F401,F403
from ._text import *  # noqa: F401,F403
from ._mol import *  # noqa: F401,F403
from ._smiles import *  # noqa: F401,F403
from ._chem import *  # noqa: F401,F403
from ._scene_build import _SceneBuild
from ._scene_arrows import _SceneArrows
from ._scene_finish import _SceneFinish, side_by_side, layout_hits  # noqa: F401 (public: the comparison and layout helpers)
from ._cdxml import _SceneCDXML
from ._scene_profile import _SceneProfile
from ._scene_mechanism import _SceneMechanism
from ._calc import *  # noqa: F401,F403
from ._calc import _SceneCalc
from ._update import check_update  # noqa: F401 (opt-in release check; SKILL.md section 1)


class Scene(_SceneBuild, _SceneArrows, _SceneFinish, _SceneCDXML, _SceneProfile, _SceneMechanism, _SceneCalc):
    """A figure: structures, arrows, marks and text, laid out and drawn."""


def _share():
    """Give every module the names this package holds (all of _core ... _chem, _calc, Scene, its mixins, side_by_side and
    layout_hits), so code anywhere sees them at call time as in a single module; a module's own name wins."""
    from . import _core, _text, _mol, _smiles, _chem, _scene_build, _scene_arrows, _scene_finish, _cdxml, _scene_profile, _scene_mechanism, _calc
    mods = (_core, _text, _mol, _smiles, _chem, _scene_build, _scene_arrows, _scene_finish, _cdxml, _scene_profile, _scene_mechanism, _calc)
    names = {k: v for k, v in globals().items() if not k.startswith("__")}
    for m in mods:
        for k, v in names.items(): vars(m).setdefault(k, v)
_share()
