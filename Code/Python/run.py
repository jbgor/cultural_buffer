"""Build model inputs and all article figures without reading archived results."""
from pathlib import Path
import sys,subprocess
for name in ('prepare','assemble','formal_figures','supplementary_pathways'):
    subprocess.run([sys.executable,str(Path(__file__).with_name(name+'.py'))],check=True)
