"""Run the authenticated source of the two spherical B/D checkpoints on demand."""

from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
from shutil import copyfile
from sys import modules
from tempfile import TemporaryDirectory

from NUMERIA_P93V186.reference_diagonal import SOURCE_SHA, SUPPORT_SHA
from NUMERIA_P93V186.scheduler import file_hash, require


def main():
    here = Path(__file__).resolve().parent
    source = here/"spherical-sweep-source.py"
    support = here.parent/"NUMERIA_P93V185B/recompute_increment.py"
    require(file_hash(source) == SOURCE_SHA and file_hash(support) == SUPPORT_SHA,
            "spherical replay sources differ from the worker metadata")
    with TemporaryDirectory(prefix="numeria-spherical-") as directory:
        isolated = Path(directory)
        exact_source = isolated/source.name
        copyfile(source,exact_source)
        copyfile(support,isolated/support.name)
        spec = spec_from_file_location("NUMERIA_P93V185B.v186f_spherical_replay",exact_source)
        runner = module_from_spec(spec)
        modules[spec.name] = runner
        spec.loader.exec_module(runner)
        runner.main()


if __name__ == "__main__":
    main()
