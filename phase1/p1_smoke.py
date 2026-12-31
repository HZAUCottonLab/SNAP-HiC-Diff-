"""Import only. Do not instantiate models, distributions or data readers."""
import sys
from importlib import import_module
from p1_common import pt_cli, V3, ROOT, MODULES, Path, require


def smoke():
    import scipy, h5py, numpy
    if sys.argv[1] == "pt":
        import torch, p1_inverse_ppi, p1_train_eval
        print("PT imports", torch.__version__)
    else:
        import cooler, pyBigWig, pandas, sklearn, numba, TracyWidom, yaml, joblib
        import p1_tensor_pack, p1_mcool_yy1, p1_counterfactual_snap, p1_inverse_ppi
    sys.path.insert(0, str(V3))
    modules = ["code_provenance"] if sys.argv[1] == "pt" else MODULES
    for name in modules:
        module = import_module(name.removesuffix("/__init__").replace("/", "."))
        source = Path(module.__file__).resolve()
        require(source == ROOT/"vendor_snap/scripts"/(name+".py"), source)
    print(sys.argv[1], len(modules), "vendor imports OK", V3)


if __name__ == "__main__":
    (pt_cli(smoke) if sys.argv[1] == "pt" else smoke())
