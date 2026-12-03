"""config.ini: the shipped file, and how a broken one is refused."""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import pytest

from latticegen2 import config

ROOT = Path(__file__).resolve().parents[1]

GOOD = """[gui]
orientation_view_triangles = 4000
orientation_drag_triangles = 700
bad_geometry_view_triangles = 12000   # an inline comment
bad_geometry_drag_triangles = 1500
"""


def _write(tmp_path, text):
    p = tmp_path / "config.ini"
    p.write_text(text, encoding="utf-8")
    return p


def test_the_shipped_file_is_valid_and_each_drag_copy_is_the_smaller():
    gui = config.load(ROOT / "config.ini").gui
    assert gui.orientation_drag_triangles < gui.orientation_view_triangles
    assert gui.bad_geometry_drag_triangles < gui.bad_geometry_view_triangles


def test_the_default_path_is_beside_the_launchers(monkeypatch):
    monkeypatch.delenv(config.ENV_VAR, raising=False)
    assert config.default_path() == ROOT / "config.ini"
    assert (ROOT / "latticegen2.bat").is_file()


def test_the_environment_variable_overrides_the_path(tmp_path, monkeypatch):
    p = _write(tmp_path, GOOD.replace("4000", "5000"))
    monkeypatch.setenv(config.ENV_VAR, str(p))
    assert config.load().gui.orientation_view_triangles == 5000


@pytest.mark.parametrize("text, words", [
    (None, "does not exist"),
    ("orientation_view_triangles = 1\n", "not a valid INI file"),
    ("[other]\nx = 1\n" + GOOD, "unknown section [other]"),
    ("[GUI]\n", "unknown section"),
    (GOOD.replace("bad_geometry_drag_triangles = 1500\n", ""),
     "missing the setting 'bad_geometry_drag_triangles'"),
    (GOOD + "orientation_veiw_triangles = 1\n", "unknown setting 'orientation_veiw_triangles'"),
    (GOOD.replace("= 4000", "= lots"), "must be a whole number, not 'lots'"),
    (GOOD.replace("= 4000", "= 99"), "must be from 100 to 1,000,000, not 99"),
    (GOOD.replace("= 4000", "= 40000000"), "must be from 100 to 1,000,000, not 40,000,000"),
    (GOOD.replace("= 4000", "= 4000\norientation_view_triangles = 5"), "not a valid INI file"),
])
def test_a_broken_file_is_refused_with_one_reason(tmp_path, text, words):
    p = tmp_path / "config.ini" if text is None else _write(tmp_path, text)
    with pytest.raises(config.ConfigError) as exc:
        config.load(p)
    assert words in str(exc.value)
    assert str(p) in str(exc.value)
    assert exc.value.exit_code == 2


def test_a_run_with_a_broken_file_exits_2_before_anything_else(tmp_path):
    p = _write(tmp_path, GOOD.replace("= 1500", "= few"))
    import os

    env = dict(os.environ, **{config.ENV_VAR: str(p)})
    out = subprocess.run(
        [sys.executable, str(ROOT / "src" / "main.py"), "-i", "nothing.step",
         "-cc", "10", "-t", "1.5", "-o", str(tmp_path / "x")],
        capture_output=True, text=True, env=env, cwd=tmp_path)
    assert out.returncode == 2
    lines = out.stderr.strip().splitlines()
    assert len(lines) == 1 and lines[0].startswith("FAILED: ")
    assert "bad_geometry_drag_triangles" in lines[0]
    assert not list(tmp_path.glob("x*"))


def test_a_byte_order_mark_is_accepted(tmp_path):
    p = tmp_path / "config.ini"
    p.write_bytes(GOOD.encode("utf-8-sig"))     # starts with a byte-order mark
    assert config.load(p).gui.orientation_view_triangles == 4000


def test_the_preview_helper_does_not_need_config_ini(tmp_path):
    import os

    env = dict(os.environ, **{config.ENV_VAR: str(tmp_path / "absent.ini")})
    out = subprocess.run(
        [sys.executable, str(ROOT / "src" / "main.py"), "--preview-mesh", "a", "b"],
        capture_output=True, text=True, env=env, cwd=tmp_path)
    assert out.returncode == 2
    assert "--max-triangles" in out.stderr and "settings file" not in out.stderr
