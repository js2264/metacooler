"""``metacooler --help`` imports no heavy library.

``cli/main.py`` imports every command's module to register it, so a module-level
import in any of them is paid by every help page, every typo and every shell
completion: numpy, pandas, h5py, cooler and scipy took ``metacooler --help``
from 0.2 s to 0.9 s. A command imports them inside its function, and reads the
defaults its options show from :mod:`metacooler._defaults`, which imports
nothing (docs/internals.md#commands).
"""

from __future__ import annotations

import subprocess
import sys

import metacooler._defaults as defaults
from metacooler import ps, qc, schema

#: What a help page must not import.
HEAVY = ("numpy", "pandas", "h5py", "cooler", "scipy")

# Renders every help page of the command line, then prints the heavy modules
# loaded, if any.
_RENDER_EVERY_HELP_PAGE = f"""
import sys

from click.testing import CliRunner

from metacooler.cli.main import cli


def pages(group, prefix=()):
    yield prefix
    for name, command in group.commands.items():
        if hasattr(command, "commands"):
            yield from pages(command, (*prefix, name))
        else:
            yield (*prefix, name)


runner = CliRunner()
for argv in pages(cli):
    result = runner.invoke(cli, [*argv, "--help"])
    assert result.exit_code == 0, (argv, result.output)
print(" ".join(name for name in {HEAVY!r} if name in sys.modules))
"""


def test_no_help_page_imports_a_heavy_library():
    """Every help page, in an interpreter of its own: this one imported them
    all long ago, as ``test_dump_into_a_closed_pipe_reports_nothing`` needs a
    real pipe that ``CliRunner`` cannot give."""
    result = subprocess.run(
        [sys.executable, "-c", _RENDER_EVERY_HELP_PAGE],
        capture_output=True,
        text=True,
        check=False,
        timeout=300,
    )
    assert result.returncode == 0, result.stderr
    loaded = result.stdout.split()
    assert not loaded, (
        f"metacooler --help imports {', '.join(loaded)}: import them inside the "
        "command's function, and read an option's default from "
        "metacooler._defaults (python -X importtime shows who imports them)."
    )


def test_the_defaults_are_those_of_their_modules():
    """The command line shows the defaults the library uses: one object each."""
    assert schema.DEFAULT_CHUNKSIZE is defaults.DEFAULT_CHUNKSIZE
    assert schema.LAYOUT_CHOICES is defaults.LAYOUT_CHOICES
    assert schema.Layout is defaults.Layout
    assert qc.DEFAULT_DISTANCE_THRESHOLD is defaults.DEFAULT_DISTANCE_THRESHOLD
    assert qc.PAIRS_DISTANCE_THRESHOLD is defaults.PAIRS_DISTANCE_THRESHOLD
    assert ps.DEFAULT_BINS_PER_DECADE is defaults.DEFAULT_BINS_PER_DECADE
