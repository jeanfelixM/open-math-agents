# Reproducing the six-family phase and fiber bounds

The [manuscript](six-extensions.md) uses the row order of [the six-angle classification](../seven-next/six-angles.md). Its reduction from eleven off-circle sites uses the earlier [seven-site circle result](../seven-variable/variable-families.md). All other calculations are contained in this directory. The checked environment was CPython 3.12.1 and SymPy 1.12.

Run the following commands in this directory.

```text
python -B curves.py 0 1 2 3 4 5
python -B projection.py 1 3
python -B fibers.py 1
python -B fibers.py 3
python -B continuous.py
python -B torsion.py
python -B singular.py 0 2
python -B catalog.py 0 2
```

The first command asserts the two incidence maxima stated for every row in the manuscript. The second recomputes the projected candidates and compares the sets with [critical-1.txt](critical-1.txt) and [critical-3.txt](critical-3.txt). Each of the next two commands checks every critical number-field fiber of its row. The second command also accepts `--late`, which intersects univariate projection factors before the final factorization. The next two programs verify the rational and cyclotomic examples. The last two print the effective counts for the seven-chord families, including the component lists saved in [catalog-0.txt](catalog-0.txt) and [catalog-2.txt](catalog-2.txt).

The complete source set for these commands is [curves.py](curves.py), [projection.py](projection.py), [fibers.py](fibers.py), [continuous.py](continuous.py), [torsion.py](torsion.py), [singular.py](singular.py), and [catalog.py](catalog.py). All arithmetic in the proof is over exact rational, polynomial or algebraic number fields. No external geometrical data are needed for replay.
