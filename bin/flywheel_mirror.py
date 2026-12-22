"""Refresh data/flywheel_all.md and data/flywheel_nodes.json (read only). Usage: flywheel_mirror.py <flywheel cli path>"""
import json, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

CLI, ROOT, DATA = sys.argv[1], "2a1283d1-0b15-488a-84bf-0670285be93c", Path(__file__).resolve().parents[1] / "data"


def call(*args):
    for _ in range(3):
        r = subprocess.run([CLI, *args, "--env", "prod", "--format=json"], capture_output=True, text=True)
        if r.returncode == 0:
            return json.loads(r.stdout)
    raise RuntimeError(f"{args}: {r.stderr[-300:]}")


nodes, cursor = [], None
while True:
    page = call("hosted:problem:nodes", ROOT, "--first", "100", *(["--after", cursor] if cursor else []))
    nodes += page["nodes"]
    cursor = page.get("next_cursor") or page.get("end_cursor")
    if not cursor or not page.get("has_more", True):
        break
print(page["totals"], len(nodes), [k for k in page if k != "nodes"])

known = {n["node_id"] for n in json.load(open(DATA / "flywheel_nodes.json"))}
new = [n for n in nodes if n["node_id"] not in known]
with ThreadPoolExecutor(4) as ex:
    full = list(ex.map(lambda n: call("hosted:node:get", n["node_id"]), new))
print("new", len(new), list(full[0])[:20] if full else "")
with open(DATA / "flywheel_all.md", "a") as f:
    for n, d in zip(new, full):
        d = d.get("node", d)
        f.write(f"\n\n# NODE {n['node_id']} | {n['title']}\nparents: {n['parent_ids']}\nsummary: {d.get('summary')}\n\n{d.get('content') or d.get('content_md') or d.get('body') or ''}\n")
json.dump(nodes, open(DATA / "flywheel_nodes.json", "w"))
