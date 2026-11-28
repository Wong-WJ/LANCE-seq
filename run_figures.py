"""Execute the figure notebooks in order and save their outputs. / 顺序运行并保存notebook输出。

Usage: python run_figures.py --figure 4
       python run_figures.py --figure 5
       python run_figures.py

No Jupyter server is required. The notebooks can also run directly in Jupyter.
"""
from pathlib import Path
import argparse
import base64
import contextlib
import io
import json
import os
import sys
import time
import traceback
import warnings


def run_notebook(path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from PIL import Image

    path = Path(path).resolve()
    notebook = json.loads(path.read_text(encoding="utf-8"))
    original_dir = Path.cwd()
    original_show = plt.show
    old_sys_path = sys.path.copy()
    os.chdir(path.parent)
    sys.path.insert(0, str(path.parent))
    namespace = {"__name__": "__main__"}
    active_outputs = []

    def preview(*args, **kwargs):
        for number in plt.get_fignums():
            fig = plt.figure(number)
            buffer = io.BytesIO()
            fig.savefig(buffer, format="png", dpi=135, facecolor="white")
            buffer.seek(0)
            picture = Image.open(buffer).convert("RGB")
            picture.thumbnail((1200, 1200))
            encoded = io.BytesIO()
            picture.save(encoded, format="PNG")
            active_outputs.append({"output_type": "display_data", "metadata": {},
                "data": {"image/png": base64.b64encode(encoded.getvalue()).decode("ascii"),
                         "text/plain": [f"Figure preview ({len(fig.axes)} axes)"]}})
        # The export helper closes each figure immediately after this display call.

    plt.show = preview
    start = time.monotonic()
    try:
        count = 0
        for cell in notebook["cells"]:
            if cell["cell_type"] != "code":
                continue
            count += 1
            cell["execution_count"] = count
            active_outputs = []
            cell["outputs"] = active_outputs
            source = "".join(cell["source"])
            print(f"{path.name}: cell {count} starting", flush=True)
            stream = io.StringIO()
            try:
                with contextlib.redirect_stdout(stream), contextlib.redirect_stderr(stream), warnings.catch_warnings(record=True) as caught:
                    warnings.simplefilter("always")
                    exec(compile(source, f"{path.name}:cell{count}", "exec"), namespace)
                if stream.getvalue():
                    active_outputs.insert(0, {"output_type": "stream", "name": "stdout", "text": stream.getvalue().splitlines(True)})
                distinct_warnings = list(dict.fromkeys(f"{w.category.__name__}: {w.message}\n" for w in caught))
                if distinct_warnings:
                    active_outputs.append({"output_type": "stream", "name": "stderr", "text": distinct_warnings})
            except Exception as exc:
                active_outputs.append({"output_type": "error", "ename": type(exc).__name__, "evalue": str(exc),
                                       "traceback": traceback.format_exc().splitlines()})
                path.write_text(json.dumps(notebook, ensure_ascii=False, indent=1) + "\n", encoding="utf-8")
                raise
            print(f"{path.name}: cell {count} complete ({time.monotonic()-start:.1f}s elapsed)", flush=True)
        notebook["metadata"]["execution"] = {"status": "completed", "code_cells": count,
                                             "duration_seconds": round(time.monotonic()-start, 2)}
        path.write_text(json.dumps(notebook, ensure_ascii=False, indent=1) + "\n", encoding="utf-8")
    finally:
        plt.show = original_show
        plt.close("all")
        sys.path[:] = old_sys_path
        os.chdir(original_dir)
    return notebook


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--figure", choices=["4", "5"], help="Run only this figure; default: both")
    args = parser.parse_args()
    root = Path(__file__).resolve().parent
    for figure in [args.figure] if args.figure else ["4", "5"]:
        run_notebook(root / f"Figure {figure}" / f"LANCE-seq_Figure{figure}.ipynb")


if __name__ == "__main__":
    main()
