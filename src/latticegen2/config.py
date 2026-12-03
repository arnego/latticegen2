"""The application's own settings, read from ``config.ini`` in the application
folder -- the folder holding ``latticegen2.bat`` / ``latticegen2.sh`` and
``src/``.

These tune the tool itself, never the product: nothing here can change the
geometry a run writes. Product parameters stay on the command line
(specification.md §3), where the ``.log`` and the STEP header record them.

The file is read once, early, by :func:`latticegen2.__main__.main`, so a
missing or malformed file is refused before anything else happens, with one
line naming the file, the setting and what is wrong (exit 2). Every setting is
required and an unknown one is refused too: a misspelt name would otherwise be
silently ignored and its default used, which is the failure hardest to notice.

Standard library only, since the window imports it (:mod:`latticegen2.gui`).
"""

from __future__ import annotations

import configparser
import os
from dataclasses import dataclass, fields
from pathlib import Path

from .errors import LatticeGenError

FILE_NAME = "config.ini"

#: Overrides where the file is looked for.
ENV_VAR = "LATTICEGEN2_CONFIG"


class ConfigError(LatticeGenError):
    """``config.ini`` missing, unreadable or invalid (exit 2), before any
    computation starts."""

    exit_code = 2


@dataclass(frozen=True)
class GuiSettings:
    """``[gui]``: triangle caps of the window's two 3D views
    (specification.md §3.1). Each is the most triangles drawn; a part whose
    mesh is finer is coarsened, then thinned, to fit."""

    orientation_view_triangles: int
    orientation_drag_triangles: int
    bad_geometry_view_triangles: int
    bad_geometry_drag_triangles: int


@dataclass(frozen=True)
class Settings:
    gui: GuiSettings


#: Smallest and largest value each ``[gui]`` setting accepts. A cap below a
#: few hundred triangles cannot show a part's shape at all; one far past a
#: million asks the preview mesher for a mesh that can exhaust memory, which a
#: mistyped extra zero should not be able to do.
GUI_MINIMUM = 100
GUI_MAXIMUM = 1_000_000


def default_path() -> Path:
    """Where the file is read from: ``$LATTICEGEN2_CONFIG`` if set, otherwise
    the application folder, two levels above this package (``src/latticegen2``)."""
    env = os.environ.get(ENV_VAR)
    if env:
        return Path(env)
    return Path(__file__).resolve().parents[2] / FILE_NAME


def load(path: "str | os.PathLike | None" = None) -> Settings:
    """Read and check the file; raise :class:`ConfigError` naming what is
    wrong."""
    path = Path(path) if path is not None else default_path()
    where = f"the settings file {path}"
    if not path.is_file():
        raise ConfigError(
            f"{where} does not exist. latticegen2 needs it beside latticegen2.bat / "
            f"latticegen2.sh; restore it from the release bundle or the repository"
            f" (or set {ENV_VAR} to its location).")
    parser = configparser.ConfigParser(
        inline_comment_prefixes=("#", ";"), interpolation=None)
    try:
        # utf-8-sig: an editor that writes a byte-order mark (older Notepad's
        # "UTF-8") would otherwise glue it to the first section header.
        with open(path, encoding="utf-8-sig") as fh:
            parser.read_file(fh)
    except (OSError, UnicodeDecodeError) as exc:
        raise ConfigError(f"could not read {where}: {exc}") from exc
    except configparser.Error as exc:
        first = str(exc).splitlines()[0]
        raise ConfigError(f"{where} is not a valid INI file: {first}") from exc

    unknown = [s for s in parser.sections() if s != "gui"]
    if unknown:
        raise ConfigError(f"{where} has an unknown section [{unknown[0]}]; "
                          f"the sections are: [gui].")
    if not parser.has_section("gui"):
        raise ConfigError(f"{where} has no [gui] section.")
    return Settings(gui=_section(parser, "gui", GuiSettings, GUI_MINIMUM,
                                 GUI_MAXIMUM, where))


def _section(parser, name: str, cls, minimum: int, maximum: int, where: str):
    names = [f.name for f in fields(cls)]
    sec = parser[name]
    for key in sec:
        if key not in names:
            raise ConfigError(f"{where} has an unknown setting '{key}' in [{name}]; "
                              f"the settings there are: {', '.join(names)}.")
    values = {}
    for key in names:
        if key not in sec:
            raise ConfigError(f"{where} is missing the setting '{key}' in [{name}].")
        raw = sec[key].strip()
        try:
            value = int(raw)
        except ValueError:
            raise ConfigError(f"{where}: [{name}] {key} must be a whole number, "
                              f"not '{raw}'.") from None
        if not minimum <= value <= maximum:
            raise ConfigError(f"{where}: [{name}] {key} must be from {minimum} to "
                              f"{maximum:,}, not {value:,}.")
        values[key] = value
    return cls(**values)
