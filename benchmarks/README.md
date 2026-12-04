# Benchmarks

Each phase of the plan has an **exit criterion**, and a phase is not done
because the code runs — it is done when the criterion is demonstrated. These
scripts are how that happens.

| Script | Phase | Criterion |
|---|---|---|
| `conformation_benchmark.py` | 4 | Does the computed DFG / αC assignment reproduce KLIFS on solved structures? |
| _to write_ | 5 | Do known allosteric sites (type-III/IV binders) appear in the pocket candidate set? |
| _to write_ | 6 | Does re-docking a co-crystal ligand recover the crystal pose within a stated RMSD? |
| _to write_ | 3 | On a labelled set of kinases, pseudokinases and non-kinases: no confidently wrong calls |

All of them need network access; `conformation_benchmark.py` additionally needs
no external engine, so it is the one to run first.

```bash
python benchmarks/conformation_benchmark.py --json results/conformation.json
```

## Rules for anything added here

1. **Never fit thresholds on the set you then report agreement on.** Keep a
   held-out portion.
2. **Report the disagreements, not just the rate.** A 90% agreement rate with
   ten unexamined failures is not a result.
3. **Record the thresholds and software versions** with every result, so a
   number can be traced to the configuration that produced it.
4. **A benchmark that cannot fail is not a benchmark.** State in advance what
   outcome would mean the method is not good enough.
