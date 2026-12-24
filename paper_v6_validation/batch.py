"""Station-only launcher for the report within the allocated cgroup."""
import os, sys, subprocess
from pathlib import Path

os.environ["PATH"] = str(Path(sys.executable).parent) + ":" + os.environ["PATH"]
os.environ["WORKERS"] = str(max(1, int(os.environ["SLURM_CPUS_PER_TASK"]) - 1))
os.environ["MPLCONFIGDIR"] = str(Path("private/mpl").resolve())
subprocess.run(["bash", "run.sh", *sys.argv[1:]], check=True)
