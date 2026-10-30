"""File adapter for scalar KSSOLV SPWs; all physics stays in onfly_irrep."""
import json
import sys
from pathlib import Path


def main():
    payload = json.loads(Path(sys.argv[1]).read_text(encoding="utf-8-sig"))
    source = payload.pop("onfly_root", "")
    if source:
        src = Path(source).expanduser().resolve() / "src"
        if not (src / "onfly_irrep" / "__init__.py").is_file():
            raise ValueError("OnflyRoot must contain src/onfly_irrep")
        sys.path.insert(0, str(src))
    import numpy as np
    from scipy.io import savemat
    from onfly_irrep import irreps_from_operations, irreps_from_structure

    # MATLAB JSON can squeeze singleton vectors/arrays. Restore API shapes.
    if payload["sector"] != "single":
        raise ValueError("Only scalar SPWs are included in this public package")
    common = dict(lattice=payload["lattice"], kpoint=payload["kpoint"],
                  sector=payload["sector"], cell_policy="primitive", tol=payload["tol"])
    if "rotations" in payload:
        result = irreps_from_operations(
            **common, rotations=np.asarray(payload["rotations"]).reshape(-1, 3, 3),
            translations=np.asarray(payload["translations"]).reshape(-1, 3))
    else:
        result = irreps_from_structure(
            **common, fractional_positions=np.asarray(payload["fractional_positions"]).reshape(-1, 3),
            species=np.asarray(payload["species"]).reshape(-1), symprec=payload["symprec"])
    nops = len(result.rotations)
    xtc = np.empty((nops, 1), dtype=object)
    xrep = np.empty((len(result.irreps), nops), dtype=object)
    for i, (w, t) in enumerate(zip(result.rotations, result.translations)):
        seitz = np.eye(4)
        seitz[:3, :3], seitz[:3, 3] = w, t
        xtc[i, 0] = seitz
        for a, d in enumerate(result.irreps):
            xrep[a, i] = d[i]
    savemat(sys.argv[2], dict(
        Xtc=xtc, Xrep=xrep, translations=result.translations,
        sector=payload["sector"],
        dimensions=np.asarray(result.dimensions).reshape(-1, 1),
        kpoint=result.kpoint, operation_indices=result.operation_indices + 1,
        diagnostics_json=json.dumps(result.diagnostics),
        metadata_json=json.dumps(result.metadata),
        convention="active: x_new=W*x+t; T(n)=exp(-2*pi*i*k.n)"))


if __name__ == "__main__":
    main()
