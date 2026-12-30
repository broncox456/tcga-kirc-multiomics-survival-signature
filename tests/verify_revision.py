from pathlib import Path
import csv,math
p=Path("results/revision")
def read(n):
 with (p/n).open(encoding="utf-8-sig") as f:return list(csv.DictReader(f,delimiter="\t"))
s=read("summary.tsv")[0]
assert int(s["total"])==475 and int(s["complete"])==468 and int(s["events"])==163
assert int(s["old_stage_not_applicable"])==475
hr={r["model"]:r for r in read("cluster_hazard_ratios.tsv")}
assert math.isclose(float(hr["stage_grade_stratified"]["HR"]),1.713301,rel_tol=1e-5)
assert float(hr["stage_grade_stratified"]["CI_lower"])>1
assert float(s["delta_C"])<.01
assert float(s["ph_global"])<.05
ph={r["term"]:r for r in read("stratified_ph.tsv")}
assert float(ph["GLOBAL"]["p"])>.05
assert len(read("cluster_resampling.tsv"))==100
assert abs(float(read("cluster_pc_sensitivity.tsv")[0]["ARI"])-1)<1e-9
print("All KIRC release checks passed.")
