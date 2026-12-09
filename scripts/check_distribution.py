"""Check distribution identity, release tag and installed public exports."""
import os
from importlib.metadata import version

import artifactsRemoval


def main():
    installed_version = version("blade_spatial")
    tag = os.environ.get("RELEASE_TAG")
    if tag and tag != "v" + installed_version:
        raise SystemExit("Release tag must be v" + installed_version)
    for name in ("Artifact_remove", "Artifact_remove_HD", "ArtifactRemoveHD",
                 "run_iterative_edge_cleanup"):
        if not callable(getattr(artifactsRemoval, name, None)):
            raise SystemExit("Missing public export: " + name)
    print("Installed blade_spatial", installed_version, "from", artifactsRemoval.__file__)


if __name__ == "__main__":
    main()
