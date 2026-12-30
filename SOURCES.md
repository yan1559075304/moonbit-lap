# Sources, Provenance, and Distribution Audit (`yan1559075304/lap`)

All MoonBit source files (`*.mbt`, `cmd/main/*.mbt`) and documentation in this package are original pure-MoonBit implementations licensed under the **Apache License, Version 2.0** (see [`LICENSE`](LICENSE) and [`NOTICE`](NOTICE)).

## 1. Algorithmic Upstream References

- **SciPy (`scipy/scipy`, BSD-3-Clause)**: <https://github.com/scipy/scipy> — reference specification for rectangular `linear_sum_assignment` (Jonker-Volgenant) and sparse bipartite graph matching semantics.
- **NetworkX (`networkx/networkx`, BSD-3-Clause)**: <https://github.com/networkx/networkx> — reference specification for Edmonds Blossom maximum-weight matching and network flow structures.

## 2. Test Fixtures & Verification Scope

| Artifact / Directory | Origin | Redistributed in `mooncakes.io` Package |
| :--- | :--- | :--- |
| `*.mbt`, `*_test.mbt`, `cmd/main/*` | Original pure-MoonBit code (`yan1559075304`) | Yes (core package & CLI) |
| `LICENSE`, `NOTICE`, `README.md`, `SOURCES.md` | Verbatim OSI Apache-2.0 text & attribution docs | Yes (required compliance files) |
| `examples/public_consumer/*` | Original example consumer project (`Apache-2.0`) | No (excluded via `.moonignore`) |
| `scripts/oracle_verify.py`, `tools/check-moonc-version.py` | Original verification scripts synthesizing all test inputs at runtime | No (excluded via `.moonignore`) |

No third-party copyrighted binary datasets or external benchmark files are stored or redistributed in this repository.
