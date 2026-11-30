"""
Macaque: pick a phasing switch-error rate so simulated relatives look like real ones.

    sbatch ponderosa-improved/hive/macaque/03_calibrate_switch.sbatch

Parent-offspring (PO) pairs share IBD along the whole genome, so how fragmented their
IBD is measures phasing/genotyping artifacts directly:
  real:       pairs KING calls PO, IBD from macaque_work/macaque140.ibd.gz
  simulated:  PO pairs in the latest Ped-sim workspace (perfectly phased)
For each candidate rate, switch errors are added to the simulated genomes, hap-IBD is
rerun, and the PO pairs' segment count and total IBD are compared with the real pairs.
The rate with the closest match is reported (and written to switch_rate.txt).
"""
import argparse, glob, math, os, subprocess, sys
from pathlib import Path
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from ponderosa.validation import read_king_table  # noqa: E402
from ponderosa.simulation.phase_noise import add_switch_errors  # noqa: E402

MIN_CM = 3.0
COLS = ["id1", "h1", "id2", "h2", "chr", "start", "end", "cm"]


def pair_stats(ibd_file, pairs):
    """Segments >= 3 cM and total cM per pair, for the requested pairs."""
    want = {tuple(sorted(p)) for p in pairs}
    out = {}
    for chunk in pd.read_csv(ibd_file, sep="\t", header=None, names=COLS, dtype={"id1": str, "id2": str},
                             chunksize=2_000_000):
        chunk["key"] = [tuple(sorted(x)) for x in zip(chunk.id1, chunk.id2)]
        chunk = chunk[chunk.key.isin(want) & (chunk.cm >= MIN_CM)]
        for k, g in chunk.groupby("key"):
            n, cm = out.get(k, (0, 0.0))
            out[k] = (n + len(g), cm + g.cm.sum())
    return pd.DataFrame([(k, *v) for k, v in out.items()], columns=["pair", "segments", "cM"])


def summary(d):
    return d.segments.median(), d.cM.median()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rates", default="0,0.02,0.05,0.1,0.2,0.35,0.5")
    ap.add_argument("--work", default="macaque_work")
    ap.add_argument("--king", default="MACAQUE_140/macaque140_king.kin0")
    ap.add_argument("--real-ibd", default=None, help="default: WORK/macaque140.ibd.gz")
    ap.add_argument("--real-po", default=None, help="optional TSV of id1 id2 PO pairs instead of KING")
    a = ap.parse_args()
    work = Path(a.work)
    jar, threads = os.environ["HAPIBD_JAR"], os.environ.get("SLURM_CPUS_PER_TASK", "4")

    if a.real_po:
        real_po = [tuple(l.split()[:2]) for l in open(a.real_po) if l.strip()]
    else:
        king = read_king_table(a.king)
        po = king[king.InfType == "PO"]
        real_po = list(zip(po.ID1, po.ID2))
    real = pair_stats(a.real_ibd or work / "macaque140.ibd.gz", real_po)
    if len(real) == 0:
        sys.exit("No real PO pairs with IBD; cannot calibrate (check the KING file).")
    r_seg, r_cm = summary(real)
    print(f"real PO pairs: {len(real)}   median segments {r_seg:.0f}   median IBD {r_cm:.0f} cM")

    ws = sorted(glob.glob(str(work / "ponderosa_sim_*")), key=os.path.getmtime)[-1]
    fam = pd.read_csv(f"{ws}/simulation-everyone.fam", sep=r"\s+", header=None, dtype=str)
    sim_po = [(c, p) for c, f, m in zip(fam[1], fam[2], fam[3]) for p in (f, m) if p != "0"]
    vcf = next(p for p in (f"{ws}/simulation.vcf.gz", f"{ws}/simulation.vcf") if os.path.exists(p))
    gmap = f"{ws}/genetic.map"
    tmp = work / "calibration"
    tmp.mkdir(exist_ok=True)

    rows = []
    for rate in [float(x) for x in a.rates.split(",")]:
        if rate == 0:
            ibd = f"{ws}/simulation.ibd.gz"
        else:
            noisy = tmp / f"sim_{rate}.vcf.gz"
            add_switch_errors(vcf, str(noisy), rate, seed=1)
            subprocess.run(["java", "-Xmx24g", "-jar", jar, f"gt={noisy}", f"map={gmap}", f"nthreads={threads}",
                            f"out={tmp}/sim_{rate}"], check=True, stdout=subprocess.DEVNULL)
            noisy.unlink()
            ibd = f"{tmp}/sim_{rate}.ibd.gz"
        s_seg, s_cm = summary(pair_stats(ibd, sim_po))
        dist = abs(math.log(s_seg / r_seg)) + abs(math.log(s_cm / r_cm))
        rows.append((rate, s_seg, s_cm, dist))
        print(f"  rate {rate:5.2f}/Mb   simulated PO: median segments {s_seg:5.0f}   median IBD {s_cm:6.0f} cM"
              f"   mismatch {dist:.3f}", flush=True)

    best = min(rows, key=lambda r: r[3])
    (work / "switch_rate.txt").write_text(f"{best[0]}\n")
    print(f"\nBest match: {best[0]} switch errors per Mb "
          f"(simulated {best[1]:.0f} segments / {best[2]:.0f} cM vs real {r_seg:.0f} / {r_cm:.0f}).")
    if best[0] == 0:
        print("-> Real PO IBD is not more fragmented than simulated: phasing errors are not the problem.")
    else:
        print(f"-> Retrain:  SWITCH_PER_MB={best[0]} sbatch ponderosa-improved/hive/macaque/02_train_simulation.sbatch")


if __name__ == "__main__":
    main()
