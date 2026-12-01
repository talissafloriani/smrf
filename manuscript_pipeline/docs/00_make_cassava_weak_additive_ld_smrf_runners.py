from pathlib import Path

base = Path("docs/08_run_smrf_cassava_replicate_generic.R")
txt0 = base.read_text()

tags = ["0p1", "0p3", "0p5", "0p7"]

def replace_scenario_table(txt, tag):
    lines = txt.splitlines()
    start = None

    for i, line in enumerate(lines):
        if "scenario_table <- data.frame" in line:
            start = i
            break

    if start is None:
        raise RuntimeError("Could not find scenario_table block.")

    depth = 0
    end = None
    started = False

    for j in range(start, len(lines)):
        line = lines[j]
        depth += line.count("(")
        depth -= line.count(")")
        if "data.frame" in line:
            started = True
        if started and depth == 0:
            end = j
            break

    if end is None:
        raise RuntimeError("Could not find end of scenario_table block.")

    scenario = f"cassava_weak_additive_ld_r2_{tag}"

    new_block = f'''scenario_table <- data.frame(
  scenario = c(
    "{scenario}"
  ),
  h2_label = c("0.1"),
  qtn_file = c(
    "Additive_Selected_QTNs.txt"
  ),
  stringsAsFactors = FALSE
)'''

    out_lines = lines[:start] + new_block.splitlines() + lines[end+1:]
    return "\n".join(out_lines) + "\n"

for tag in tags:
    txt = txt0
    txt = replace_scenario_table(txt, tag)

    txt = txt.replace(
        "cassava_genotype_numeric_additive_filtered_for_K.rds",
        f"ld_windows/cassava_weak_additive/cassava_weak_additive_ld_r2_{tag}_genotype.rds"
    )

    txt = txt.replace(
        "cassava_marker_map_filtered_for_K.csv",
        f"ld_windows/cassava_weak_additive/cassava_weak_additive_ld_r2_{tag}_marker_map.csv"
    )

    txt = txt.replace(
        "Running SMRF cassava replicate",
        f"Running SMRF cassava weak additive LD replicate r2 {tag}"
    )

    out = Path(f"docs/08_run_smrf_cassava_weak_additive_ld_r2_{tag}.R")
    out.write_text(txt)
    print("Wrote", out)
