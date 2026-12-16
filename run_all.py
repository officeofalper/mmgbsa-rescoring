"""Run the MM-GBSA rescoring over every receptor and seed. Resumable:
results/mmgbsa.json is rewritten after each complex, and finished complexes are
skipped, so the job can be stopped and restarted.
"""
import os, json, time, sys
import mmgbsa as M

RECEPTORS = ["4RMH", "4RMG", "9FDR", "5MAT", "3ZGV", "1J8F", "3ZGO"]
SEEDS = [1, 2, 3, 4, 5]
OUT = "results/mmgbsa.json"


def main():
    os.makedirs("results", exist_ok=True)
    done = json.load(open(OUT)) if os.path.exists(OUT) else {}
    todo = [(p, s) for p in RECEPTORS for s in SEEDS if f"{p}_s{s}" not in done]
    print(f"{len(done)} done, {len(todo)} to go", flush=True)
    for pid, seed in todo:
        r = M.one(pid, seed)
        done[f"{pid}_s{seed}"] = r
        json.dump(done, open(OUT, "w"), indent=1)
        print(f"{pid} s{seed}: dG {r['dG']:8.2f} kcal/mol  ({r['seconds']:.0f}s)", flush=True)
    print("all done", flush=True)


if __name__ == "__main__":
    main()
