# Contribution opportunity — direct BGEN reader

The 0.3.0 PyPI introduction lists BGEN among the input formats. In the released Python package, the public direct reader is a placeholder. This can affect study design when a cohort is available only as BGEN. A small documentation change could distinguish direct import from workflows which first convert BGEN to PLINK. This finding concerns the direct reader only.

Minimal release check:

```python
import cellink as cl
cl.io.read_bgen("example.bgen")
```

The function raises `NotImplementedError` before it examines a file. A synthetic input or human genotype is unnecessary. The primary evidence is the implementation of `cellink.io.read_bgen` in the installed distribution. A release-specific documentation test could check the list of implemented readers against their actual smoke tests. No upstream issue or pull request was opened.
