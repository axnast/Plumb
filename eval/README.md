# Evaluation corpora

This directory holds the *procedural* corpora, the frozen manifests and the
recorded results. Hand-authored failure cases live in `corpus/`.

## Generate a development corpus

```sh
python eval/gen_cases.py --namespace C1 --count 2000 --out eval/corpus/C1.jsonl
```

A case is fully determined by `SHA256("C1/<index>")`, so the file can be
regenerated identically anywhere.

## Held-out split

`eval/heldout/manifest.json` is the commitment for C5. It stores the namespace,
counts, selection rules and the SHA256 of the synthetic case-id list. The
manifest is generated with:

```sh
python eval/gen_cases.py --write-heldout-manifest eval/heldout/manifest.json
python eval/gen_cases.py --verify eval/heldout/manifest.json
```

Do not generate C5 geometry before the Phase 8 gate. See
`docs/EVAL_PROTOCOL.md` §6.

## Layout

| Path | Purpose |
|---|---|
| `gen_cases.py` | deterministic generator for C1/C5 |
| `check_oracle.py` | run the torture corpus against the OCP oracle |
| `corpus/C1.jsonl` | generated development cases (not committed) |
| `heldout/manifest.json` | sealed C5 commitment |
| `manifests/` | frozen C3/C5 manifests (added before Phase 8) |
| `oracle_cache/` | committed OCP reference results, keyed by case hash |
| `results/` | one JSON report per evaluation run |

`eval/corpus/` is gitignored (regenerate it); the oracle cache and the run
reports are committed so CI does not need OpenCascade.
