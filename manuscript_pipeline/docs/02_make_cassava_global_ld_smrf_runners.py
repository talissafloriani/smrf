from pathlib import Path

base = Path("docs/08_run_smrf_cassava_replicate_generic.R")
txt0 = base.read_text()

configs = [
    {
        "arch": "strong_additive",
        "h2": "0.99",
        "qtn_file": "Additive_Selected_QTNs.txt"
    },
    {
        "arch": "weak_additive",
        "h2": "0.1",
        "qtn_file": "Additive_Selected_QTNs.txt"
    }
]

tags = ["0p1", "0p3", "0p5", "0p7"]

def replace_scenario_table(txt, scenario, h2, qtn_file):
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

    new_block = f'''scenario_table <- data.frame(
  scenario = c(
    "{scenario}"
  ),
  h2_label = c("{h2}"),
  qtn_file = c(
    "{qtn_file}"
  ),
  stringsAsFactors = FALSE
)'''

    out_lines = lines[:start] + new_block.splitlines() + lines[end+1:]
    return "\n".join(out_lines) + "\n"

for cfg in configs:
    for tag in tags:
        arch = cfg["arch"]
        scenario = f"cassava_{arch}_global_ld_r2_{tag}"

        txt = txt0
        txt = replace_scenario_table(txt, scenario, cfg["h2"], cfg["qtn_file"])

        txt = txt.replace(
            "cassava_genotype_numeric_additive_filtered_for_K.rds",
            f"global_ld_windows/cassava_{arch}/cassava_{arch}_global_ld_r2_{tag}_genotype.rds"
        )

        txt = txt.replace(
            "cassava_marker_map_filtered_for_K.csv",
            f"global_ld_windows/cassava_{arch}/cassava_{arch}_global_ld_r2_{tag}_marker_map.csv"
        )

        out = Path(f"docs/08_run_smrf_cassava_{arch}_global_ld_r2_{tag}.R")
        out.write_text(txt)
        print("Wrote", out)
