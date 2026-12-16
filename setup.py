import os
import re
import shutil
import subprocess

from setuptools import setup
from setuptools.command.build_py import build_py

ROOT = os.path.dirname(os.path.abspath(__file__))
LIBRARY_NAMES = ("libTRICAL.so", "libTRICAL.dylib", "TRICAL.dll",
                 "libTRICAL.dll")


def _read_pep440_version():
    """Derive a PEP 440 version string from include/TRICAL.h."""
    header = os.path.join(ROOT, "include", "TRICAL.h")
    with open(header, encoding="utf-8") as f:
        text = f.read()
    nums = {}
    for part in ("MAJOR", "MINOR", "PATCH"):
        m = re.search(rf"^#define\s+TRICAL_VERSION_{part}\s+([0-9]+)\s*$", text, re.MULTILINE)
        if not m:
            raise RuntimeError(f"{header} does not define TRICAL_VERSION_{part}")
        nums[part] = m.group(1)
    m = re.search(r'^#define\s+TRICAL_VERSION_PRERELEASE\s+"([0-9A-Za-z.+-]*)"\s*$', text, re.MULTILINE)
    if not m:
        raise RuntimeError(f"{header} does not define TRICAL_VERSION_PRERELEASE")
    pre = m.group(1)
    base = f"{nums['MAJOR']}.{nums['MINOR']}.{nums['PATCH']}"
    if not pre:
        return base
    if pre == "dev":
        return f"{base}.dev0"
    m_rc = re.fullmatch(r"rc\.([0-9]+)", pre)
    if m_rc:
        return f"{base}rc{m_rc.group(1)}"
    m_dev = re.fullmatch(r"dev\.([0-9]+)", pre)
    if m_dev:
        return f"{base}.dev{m_dev.group(1)}"
    return f"{base}-{pre}"


class build_trical(build_py):
    description = """Build the TRICAL shared library"""

    def run(self):
        # Build the shared library out of tree, then put it in the package
        build_dir = os.path.join(ROOT, "build", "trical")
        os.makedirs(build_dir, exist_ok=True)

        subprocess.check_call(["cmake", "-DCMAKE_BUILD_TYPE=Release", ROOT],
                              cwd=build_dir)
        subprocess.check_call(["cmake", "--build", ".", "--target", "TRICAL",
                               "--config", "Release"], cwd=build_dir)

        package_dir = os.path.join(ROOT, "python", "TRICAL")
        for directory, _, files in os.walk(build_dir):
            for name in files:
                if name in LIBRARY_NAMES:
                    shutil.copy(os.path.join(directory, name), package_dir)

        build_py.run(self)


with open(os.path.join(ROOT, "README.md")) as f:
    long_description = f.read()

setup(
    name="trical",
    url="https://github.com/sfwa/TRICAL",
    author="Ben Dyer",
    author_email="",
    version=_read_pep440_version(),
    description="""Real-time scale and bias calibration algorithm for \
tri-axial field sensors (e.g. magnetometers).""",
    long_description=long_description,
    long_description_content_type="text/markdown",
    package_dir={"": "python"},
    packages=["TRICAL"],
    package_data={
        "TRICAL": list(LIBRARY_NAMES)
    },
    license="MIT License",
    classifiers=[
        "Development Status :: 5 - Production/Stable",
        "License :: OSI Approved :: MIT License",
        "Operating System :: OS Independent",
        "Programming Language :: Python :: 3",
        "Topic :: Software Development :: Libraries"
    ],
    python_requires=">=3.6",
    cmdclass={"build_py": build_trical}
)
