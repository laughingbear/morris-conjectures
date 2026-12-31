# Complementary facets and the degree of linear complementarity maps

A proof of two conjectures of W. D. Morris Jr.

Laughing Bear, independent researcher. ORCID: 0009-0000-5554-3174

Label the 2n vertices of a simplicial (n-1)-polytope in n pairs, and call a facet
complementary if it contains no pair. There are at most n C(n-1, floor((n-1)/2))
complementary facets. Consequently the degree of an n x n linear complementarity map is at
most C(n-1, floor((n-1)/2)) in absolute value. Both bounds are attained. The proof uses the
face ring of the polytope and the hard Lefschetz theorem.

* `paper/` the paper (PDF and LaTeX source)
* `anc/` `check.py`, random exact tests of the statements used in the proof (standard
  Python, about a minute), and its output. It is not part of the proof.

## Use of AI

The author posed the problem and directed the investigation, which was carried out with AI systems. The reduction from the degree to complementary facets is due to Morris (1990, 1992). It was found again during this work, after an analysis of the conjecture through two affine cuts of the cube which GPT Pro (OpenAI) gave in answer to a brief drafted by the AI assistant Claude (Anthropic). The face ring argument and the Lefschetz step are Claude's, and Claude drafted the text. The proof and the text were read by separate Claude sessions which had not written them. No human has checked the proofs.

## Licence

The code in `anc/` is released under the MIT licence (see `LICENSE`). The paper is released
under CC BY 4.0, https://creativecommons.org/licenses/by/4.0/
