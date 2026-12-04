"""r00c  Bulk gap and Chern number of the phonon-distorted Wang crystal at the ring
resolution (16 px/a), using 03_phonons_bulk.run() unchanged except RES.
Needed because the ring analysis must use each distorted crystal's OWN gap as its window
(the undistorted gap is wrong once the gap moves or narrows)."""
import json, os, sys, importlib.util
from multiprocessing import Pool
from common import *
spec = importlib.util.spec_from_file_location("ph03", os.path.join(PARENT, "03_phonons_bulk.py"))
ph03 = importlib.util.module_from_spec(spec); spec.loader.exec_module(ph03); ph03.RES = RES
AMPS = [0.04, 0.08, 0.12, 0.18, 0.20, 0.22, 0.24, 0.26, 0.30, 0.36]
def job(a):
    ph03.RES = RES
    return ph03.run(a)
if __name__ == "__main__":
    jobs = [(p, A, YIG_KAPPA) for p in ph03.CFG for A in AMPS if p == "acL_q2" or A in (0.04, 0.08, 0.12, 0.18, 0.26, 0.36)]
    jobs.sort(key=lambda j: -np.prod(ph03.CFG[j[0]]["ns"]))
    out = []
    with Pool(4) as p:
        for r in p.imap_unordered(job, jobs):
            print(r["name"], r["A"], round(r["gap_lo"], 4), round(r["gap_hi"], 4), round(r["C"], 3), int(r["secs"]), flush=True); out.append(r)
    json.dump(out, open(f"{OUT}/data/r00c_phonon_bulk16.json", "w"), indent=1)
