from pathlib import Path
from setuptools import setup, find_packages

ROOT = Path(__file__).resolve().parent
README_PATH = ROOT / "README.md"
LONG_DESCRIPTION = README_PATH.read_text(encoding="utf-8") if README_PATH.exists() else ""

setup(
    name="blade_spatial",
    version="0.2.0",
    description="Artifact removal workflows for Visium and Visium HD spatial transcriptomics data",
    long_description=LONG_DESCRIPTION,
    long_description_content_type="text/markdown",
    author="Kummerfeld Lab",
    license="MIT",
    license_files=["LICENSE"],
    author_email="kummerfeldlab@umich.edu",
    url="https://github.com/KummerfeldLab/BLADE",
    project_urls={
        "Source": "https://github.com/KummerfeldLab/BLADE",
        "Issues": "https://github.com/KummerfeldLab/BLADE/issues",
    },
    packages=find_packages(exclude=("old_ver", "tests", "tests.*")),
    python_requires=">=3.8",
    install_requires=[
        "numpy",
        "pandas",
        "scipy",
        "matplotlib",
        "h5py",
        "pyarrow",
    ],
    keywords=["spatial transcriptomics", "artifact removal", "Visium"],
    include_package_data=True,
)
