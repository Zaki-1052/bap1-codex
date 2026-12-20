# setup/environments/check_python.py
import argparse
from importlib import import_module, metadata
from pathlib import Path
import platform
import sys

parser = argparse.ArgumentParser()
parser.add_argument("prefix", type=Path)
prefix = parser.parse_args().prefix.resolve(strict=True)
if Path(sys.prefix).resolve() != prefix:
    raise RuntimeError(f"Wrong Python prefix: {sys.prefix}")
print("python", platform.python_version())
for name, distribution in [("cooler", "cooler"), ("numpy", "numpy"),
                           ("scipy", "scipy"), ("pandas", "pandas"),
                           ("cv2", "opencv-python"), ("skimage", "scikit-image"),
                           ("stripenn", "stripenn")]:
    module = import_module(name)
    path = Path(module.__file__).resolve(strict=True)
    print(name, metadata.version(distribution), path.relative_to(prefix))
