# The pair-specific profiles were not archived. This independent
# execution exports those means before the chromosome bootstrap.
from pathlib import Path
start=Path("verification/external/replay_88_measurements.py").read_text().split("for attempt,expected")[0]
exec(compile(start.replace("iterations/88/audit","iterations/88/pairwise"),"isolated pair keys","exec"))
new("profiles")
shutil.copyfile(src/"results/mature_input.tsv",model.OUT/"mature_input.tsv")
run("code/pairs.py")
