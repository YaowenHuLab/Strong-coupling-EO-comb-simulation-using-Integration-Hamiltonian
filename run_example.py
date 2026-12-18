"""Generate the through-port comb spectrum from the simulation notebook."""
import argparse
import json
import os
from pathlib import Path
import shutil
import tempfile

import matplotlib
matplotlib.use("Agg")

ROOT = Path(__file__).resolve().parent
NOTEBOOK = ROOT / "EO-modulated-combs-simulation-based-on-Integration-Hamiltonian.ipynb"


def execute_notebook(folder):
    """Run each code cell in order, sharing only the notebook's namespace."""
    env = {"__name__": "__main__"}
    initial = Path.cwd()
    try:
        os.chdir(folder)
        for cell in json.loads(NOTEBOOK.read_text(encoding="utf-8"))["cells"]:
            if cell["cell_type"] == "code":
                source = "".join(cell["source"])
                exec(compile(source, cell["id"], "exec"), env)
        output = env["output_dir"].resolve()
    finally:
        os.chdir(initial)
    return env, output


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refresh-docs", action="store_true",
                        help="Replace the example comb image in docs/figures/.")
    args = parser.parse_args()
    if args.refresh_docs:
        with tempfile.TemporaryDirectory() as folder:
            _, output = execute_notebook(Path(folder))
            target = ROOT / "docs" / "figures" / "output_frequency_comb.png"
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(output / target.name, target)
    else:
        _, output = execute_notebook(ROOT)
        target = output / "output_frequency_comb.png"
    print(target)
