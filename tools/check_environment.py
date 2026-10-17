"""Report interpreter, optional dependencies and configured data paths."""
import importlib.metadata
import sys
from heargrn.paths import DATA_ROOT, CELLLINE_ROOT, REPOSITORY

print('Python:', sys.version.split()[0])
print('Repository:', REPOSITORY)
print('HEARGRN_DATA_ROOT:', DATA_ROOT)
print('HEARGRN_CELLLINE_ROOT:', CELLLINE_ROOT)
for name in ['numpy','scipy','pandas','scikit-learn','matplotlib','umap-learn','h5py','pyarrow','arboreto','pymupdf','celloracle']:
    try:
        print(name, importlib.metadata.version(name))
    except importlib.metadata.PackageNotFoundError:
        print(name, 'not installed (see workflow requirements)')
