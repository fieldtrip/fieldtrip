#!/usr/bin/env python3
#
# This Python script synchronizes multiple copies of the same file in the repository.
#
# It automatically finds all copies of a file: for every file that is passed as
# argument (typically the files that changed in a push), it locates all other *.m and
# *.mex* files in the repository with the same filename and copies the changed file
# over them.
#
# Files under external/ are third-party code and are normally left alone. Only the files
# that are known mirrors of FieldTrip files elsewhere in the repository (see
# EXTERNAL_MIRRORS) are taken into account.
#
# Use as:
#   python .github/scripts/synchronize-private.py file1 file2 file3 ...

import fnmatch
import os
import re
import shutil
import sys

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

# Files in external/ are normally ignored. Only the files below are mirrors of files
# outside external/ and must stay synchronized with them. The .m* suffix also covers
# the compiled mex files (e.g. .mexa64, .mexmaca64, .mexmaci64, .mexw64).
EXTERNAL_MIRRORS = [
  'external/artinis/private/ft_fetch_sens.m*',
  'external/bemcp/mesh_icosahedron.m*',
  'external/bemcp/mesh_octahedron.m*',
  'external/bemcp/mesh_sphere.m*',
  'external/bemcp/mesh_tetrahedron.m*',
  'external/bemcp/refine.m*',
  'external/dipoli/ama2headmodel.m*',
  'external/dipoli/loadama.m*',
  'external/dipoli/mesh_icosahedron.m*',
  'external/dipoli/mesh_octahedron.m*',
  'external/dipoli/mesh_sphere.m*',
  'external/dipoli/mesh_tetrahedron.m*',
  'external/dipoli/private/find_innermost_boundary.m*',
  'external/dipoli/private/find_outermost_boundary.m*',
  'external/dipoli/private/refine.m*',
  'external/dipoli/private/solid_angle.m*',
  'external/dipoli/private/surface_inside.m*',
  'external/dss/private/artifact2boolvec.m*',
  'external/dss/private/artifact2trl.m*',
  'external/dss/private/boolvec2artifact.m*',
  'external/dss/private/trl2boolvec.m*',
  'external/openmeeg/mesh_icosahedron.m*',
  'external/openmeeg/mesh_octahedron.m*',
  'external/openmeeg/mesh_sphere.m*',
  'external/openmeeg/mesh_tetrahedron.m*',
  'external/openmeeg/private/find_innermost_boundary.m*',
  'external/openmeeg/private/find_outermost_boundary.m*',
  'external/openmeeg/private/refine.m*',
  'external/openmeeg/private/solid_angle.m*',
  'external/openmeeg/private/surface_inside.m*',
  'external/openmeeg/private/surface_normals.m*',
  'external/stats/nanmean.m*',
  'external/stats/nanstd.m*',
  'external/stats/nansum.m*',
  'external/stats/nanvar.m*',
]


def is_relevant(relpath):
    """Return True for *.m and *.mex* files."""
    return re.search(r'\.m(ex\w*)?$', os.path.basename(relpath)) is not None


def is_allowed(relpath):
    """Return True for files that may be synchronized."""
    if not is_relevant(relpath):
        return False
    if relpath.startswith('external/'):
        return any(fnmatch.fnmatch(relpath, pattern) for pattern in EXTERNAL_MIRRORS)
    return True


def build_index():
    """Return a mapping from filename to the list of synchronizable paths."""
    index = {}
    for root, dirs, files in os.walk(REPO_ROOT):
        dirs[:] = [d for d in dirs if d != '.git']
        for filename in files:
            relpath = os.path.relpath(os.path.join(root, filename), REPO_ROOT)
            if is_allowed(relpath):
                index.setdefault(filename, []).append(relpath)
    return index


def main():
    if len(sys.argv) <= 1:
        print("No arguments provided")
        return

    index = build_index()

    for changed in sys.argv[1:]:
        changed = os.path.abspath(changed)
        if not os.path.isfile(changed):
            # a deleted file cannot be used as the source
            continue

        relpath = os.path.relpath(changed, REPO_ROOT)
        if not is_allowed(relpath):
            continue

        for copy in index.get(os.path.basename(changed), []):
            if copy == relpath:
                continue
            print(f"Synced: {relpath} -> {copy}")
            shutil.copy2(changed, os.path.join(REPO_ROOT, copy))


if __name__ == "__main__":
    main()
