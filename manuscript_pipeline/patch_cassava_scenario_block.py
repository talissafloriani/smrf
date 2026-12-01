from pathlib import Path

p = Path("docs/08_run_smrf_cassava_replicate_generic.R")
lines = p.read_text().splitlines()

# Clean cosmetic labels
lines = [
    line.replace("Generic SMRF runner for sorghum simulations",
                 "Generic SMRF runner for cassava simulations")
        .replace("Running SMRF sorghum replicate",
                 "Running SMRF cassava replicate")
        .replace("SMRF sorghum replicate completed successfully.",
                 "SMRF cassava replicate completed successfully.")
    for line in lines
]

# Find scenario_info block by locating scenario = c(...)
scenario_line = None
for i, line in enumerate(lines):
    if "scenario = c(" in line:
        scenario_line = i
        break

if scenario_line is None:
    raise SystemExit("Could not find line containing scenario = c(")

# Walk backwards to beginning of data.frame block
start = scenario_line
while start >= 0 and "data.frame" not in lines[start]:
    start -= 1

if start < 0:
    raise SystemExit("Could not find data.frame start before scenario = c(")

# Walk forward to line after stringsAsFactors block closure
end = None
for i in range(start, len(lines)):
    if "stringsAsFactors" in lines[i]:
        j = i
        while j < len(lines):
            if lines[j].strip() == ")":
                end = j + 1
                break
            j += 1
        break

if end is None:
    raise SystemExit("Could not find end of scenario_info block")

new_block = """scenario_info <- data.frame(
  scenario = c(
    "cassava_strong_additive",
    "cassava_weak_additive",
    "cassava_strong_dominance",
    "cassava_weak_dominance",
    "cassava_epistasis"
  ),
  h2_label = c("0.99", "0.1", "0.99", "0.1", "0.6"),
  qtn_file = c(
    "Additive_Selected_QTNs.txt",
    "Additive_Selected_QTNs.txt",
    "Dominance_Selected_QTNs.txt",
    "Dominance_Selected_QTNs.txt",
    "Epistatic_Selected_QTNs.txt"
  ),
  stringsAsFactors = FALSE
)""".splitlines()

new_lines = lines[:start] + new_block + lines[end:]

p.write_text("\n".join(new_lines) + "\n")

print(f"Replaced scenario_info block from line {start+1} to {end}.")
print("Updated cassava SMRF script with 5 scenarios.")
