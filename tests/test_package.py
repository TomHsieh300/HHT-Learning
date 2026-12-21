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


def test_version_is_a_nonempty_string():
    assert isinstance(hht.__version__, str) and hht.__version__


def test_package_is_marked_as_typed():
    from importlib.resources import files

    assert files("hht").joinpath("py.typed").is_file()


def test_backend_names_the_implementation_that_serves_calls(backend):
    assert hht.backend() == backend


def test_every_public_name_has_an_entry_in_both_api_references():
    import pathlib

    docs = pathlib.Path(__file__).resolve().parents[1] / "docs"
    for page in ("api.md", "api.zh-TW.md"):
        headings = {line.strip() for line in (docs / page).read_text(encoding="utf-8").splitlines() if line.startswith("### ")}
        missing = [n for n in hht.__all__ if n != "__version__" and f"### `{n}`" not in headings]
        assert not missing, (page, missing)


def test_what_a_submodule_offers_is_offered_at_the_top_level():
    for m in pkgutil.iter_modules(hht.__path__):
        module = importlib.import_module(f"hht.{m.name}")
        assert set(getattr(module, "__all__", ())) <= set(hht.__all__), m.name
