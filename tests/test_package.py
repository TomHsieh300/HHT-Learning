import importlib
import pkgutil

import hht


def test_no_public_name_shadows_a_submodule():
    # `import hht.emd` must not hand back a function where a module was expected.
    modules = {m.name for m in pkgutil.iter_modules(hht.__path__)}
    assert not modules & set(hht.__all__)


def test_every_public_name_is_importable_from_the_top_level():
    for name in hht.__all__:
        assert hasattr(hht, name), name


def test_every_submodule_imports_on_its_own():
    for m in pkgutil.iter_modules(hht.__path__):
        importlib.import_module(f"hht.{m.name}")
