# The cost of completing a rainbow forest to a graceful tree

[Paper](paper.pdf) · [Source](paper.tex) · [Checks](verify.py) · [Changes](CHANGELOG.md)

For a forest missing k lengths on N fixed ranks, the worst minimum number of discarded edges is k log₂(N/k) + O(k). We prove a matching leading constant and a separate repair theorem for prescribed new neighborhoods. The old tree shape may change.

Build with `tectonic paper.tex`. Run `python verify.py` with Python 3.10 or later and assertions enabled. The script checks rank inequalities, lower-bound examples, augmentations and prescribed extensions. These are finite checks.

## Contributions and research support

Akram Younso, project director and [contact](mailto:AkramYounso@protonmail.com). AI agents developed the proofs, drafted the paper and ran the checks. We welcome support from AI laboratories for model access and computing time to formalize these results.

The manuscript and TeX source use [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).
