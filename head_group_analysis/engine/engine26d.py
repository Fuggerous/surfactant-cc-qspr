"""Load the 63Case4_26d engine (data, views, splits, members, fitting engine) without fitting anything.
import engine26d as E; ns = E.load(); ns['TrainingSetFitter'](train_rows).fit_predict(member, cfg, [eval_rows])"""
import os, sys, json, shutil
from pathlib import Path
R = Path(__file__).resolve().parents[2] / "data"  # D3, design and curation files; the notebook is read from ../../notebooks
WORK = Path(__file__).resolve().parent / "run"


def load(cells=(1, 2, 4, 5, 6, 7, 8, 9, 10, 12, 13, 14, 15, 17), quiet=True):
    WORK.mkdir(exist_ok=True)
    for f in ["Cc_dataset_D3.xlsx", "Cc_unseen_6.xlsx", "design_D0.json"]:
        shutil.copy(R / f, WORK / f)
    shutil.copytree(R / "curation", WORK / "curation", dirs_exist_ok=True)
    os.chdir(WORK)
    os.environ.setdefault("CC_JOBS", "2")
    import matplotlib; matplotlib.use("Agg")
    nb = json.load(open(R.parent / "notebooks" / "63Case4_26d_v17_MVH8_gate_anchor_current_nested_vs_regularCV_cloud_executed.ipynb", encoding="utf-8"))
    ns = {"display": (lambda *a, **k: None) if quiet else (lambda *a, **k: print(*a))}
    import io, contextlib
    for i in cells:
        src = "".join(nb["cells"][i]["source"])
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            exec(compile(src, f"26d_cell{i}", "exec"), ns)
        if not quiet:
            print(buf.getvalue())
    return ns
