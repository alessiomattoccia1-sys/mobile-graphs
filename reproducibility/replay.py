"""Replay the eight byte-preserved programs against the redistributed outputs."""
from pathlib import Path
import json
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
PHASES = ("MG03_E01", "MG04_E01", "MG05_E01", "MG06_E01", "MG07_E01", "MG08_E01", "MG10_audit", "MG11_E01")

def main():
    for phase in PHASES:
        with tempfile.TemporaryDirectory(prefix="mobile_graphs_") as folder:
            work = Path(folder)
            script = phase + ".py"
            output = phase + "_results.json"
            shutil.copyfile(ROOT / "experiments" / script, work / script)
            subprocess.run([sys.executable, "-B", script], cwd=work, check=True,
                           timeout=180, stdout=subprocess.DEVNULL)
            expected = (ROOT / "results" / output).read_bytes()
            observed = (work / output).read_bytes()
            if phase == "MG08_E01":
                mathematical = json.loads(expected)
                mathematical.pop("replay_audit")
                if mathematical != json.loads(observed):
                    raise ValueError(f"{phase}: mathematical result mismatch")
                print(f"{phase}: all mathematical fields match")
            else:
                if expected != observed:
                    raise ValueError(f"{phase}: byte comparison failed")
                print(f"{phase}: archived output byte-identical")
if __name__ == "__main__":
    main()
