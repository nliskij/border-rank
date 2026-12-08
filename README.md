# APA Matrix Multiplication Algorithms 

This repository contains (symbolic) encoding matrices for several new arbitrary precision approximate (APA) matrix multiplication algorithms. We discovered several of these through a novel search algorithm and include code for sparsifying the encoding matrices. For further background, see the paper

I. Dumitiru, O. Holtz, A. Hsu, N. Liskij, Y. Moran, R. Schneider, O. Schwartz, and S. Yuan. Fast and Stable Arbitrary Precision Approximate Matrix Multiplication. To appear.

# How to use this repository

Schemes are grouped by the canonical nondecreasing dimension triple.  Each leaf
directory contains exactly:

- `decomposition.exp` lists the rank-one terms of the family.
- `witness.json` gives the diagonal weights for the terms, either for the whole family or for each consecutive block.

Run the complete check with:

```text
python3 border_rank/verify_border_rank.py border_rank
```

To verify one pair directly:

```text
python3 border_rank/verify_border_rank.py border_rank/2x4x5/m245-br29-dg/decomposition.exp border_rank/2x4x5/m245-br29-dg/witness.json
```

The verifier applies the stored diagonal weights to the factors in each block and sums all terms by tensor coordinate and power of `t`. It checks that the negative powers cancel and the constant tensor equals `Tr(ABC)`.

## Stored bounds

| Dimensions | Best exact rank bound | Our border rank bound | Previous best border rank | Construction |
|---|---:|---:|---:|---|
| 2×3×3 | 15 | [14](border_rank/2x3x3/m233-br14-dg/) | [14][S13] | Direct DG |
| 2×3×6 | 30 | [28](border_rank/2x3x6/m236-br28-dg/) | [28][S13] | Direct DG |
| 2×4×4 | 26 | [24](border_rank/2x4x4/m244-br24-dg/) | [24][NS23] | Direct DG |
| 2×4×5 | 32 | [29](border_rank/2x4x5/m245-br29-dg/) | [30][NS23] | Direct DG |
| 2×4×6 | 39 | [36](border_rank/2x4x6/m246-br36-dg/) | [36][NS23] | Direct DG |
| 2×4×8 | 51 | 47 | [48][NS23] | [2×3×4 (18)][NS23] + [2×4×5 (29)](border_rank/2x4x5/m245-br29-dg/) |
| 2×4×9 | 58 | [53](border_rank/2x4x9/m249-br53-sum/) | [54][NS23] | 2×4×4 (24) + 2×4×5 (29) |
| 2×4×10 | 64 | [58](border_rank/2x4x10/m2410-br58-sum/) | [60][NS23] | Two copies of 2×4×5 (29) |
| 2×5×5 | 40 | [37](border_rank/2x5x5/m255-br37-dg/) | [37][S16] | Direct DG |
| 2×5×6 | 47 | [45](border_rank/2x5x6/m256-br45-dg/) | [45](border_rank_inclusion_reasons.txt) | Direct DG |
| 3×3×5 | 36 | [33](border_rank/3x3x5/m335-br33-dg/) | [34][S13] | Direct DG |
| 3×3×6 | 40 | [39](border_rank/3x3x6/m336-br39-dg/) | [39][S13] | Direct DG |
| 3×3×7 | 49 | [47](border_rank/3x3x7/m337-br47-dg/) | [47][S13] | Direct DG |
| 3×3×8 | 55 | [53](border_rank/3x3x8/m338-br53-sum/) | [53][APA] | 2×3×3 (14) + 3×3×6 (39) |
| 3×4×4 | 38 | [34](border_rank/3x4x4/m344-br34-dg/) | [35][S13] | Direct DG |
| 3×4×5 | 47 | [45](border_rank/3x4x5/m345-br45-dg/) | [45](border_rank_inclusion_reasons.txt) | Direct DG |
| 3×4×7 | 63 | [62](border_rank/3x4x7/m347-br62-dg/) | [62](border_rank_inclusion_reasons.txt) | Direct DG |
| 3×5×5 | 58 | [55](border_rank/3x5x5/m355-br55-dg/) | [56](border_rank_inclusion_reasons.txt) | Direct DG |
| 3×5×6 | 68 | [66](border_rank/3x5x6/m356-br66-sum/) | [67][APA] | Two copies of 3×3×5 (33) |
| 3×6×6 | 80 | [78](border_rank/3x6x6/m366-br78-dg/) | [78](border_rank_inclusion_reasons.txt) | Direct DG |
| 4×4×4 | 48 | [44](border_rank/4x4x4/m444-br44-dg/) | [46][S14] | Direct DG |
| 4×4×7 | 85 | [80](border_rank/4x4x7/m447-br80-dg/) | [80](border_rank_inclusion_reasons.txt) | Direct DG |

All three rank columns give upper bounds in characteristic zero. Exact rank comes from the 1 December 2026 [FMM catalogue](https://github.com/sedoglavic/fmm_digest/blob/master/fmm_sota.json). Previous best border rank comes from the 8 December 2026 comparison. [Row notes and comparison derivations](border_rank_inclusion_reasons.txt)

The 80 for 4×4×7 comes from two 40-term partial products obtained after correcting our transcription of the 2021 formula. The unadjusted comparison gives 81. [Formula, §4][SS21] · [Correction and restrictions](border_rank_inclusion_reasons.txt)

- A. V. Smirnov. The Bilinear Complexity and Practical Algorithms for Matrix Multiplication. _Computational Mathematics and Mathematical Physics_ 53 (2013), 1781–1795. [DOI][S13]
- A. V. Smirnov. The Approximate Bilinear Algorithm of Length 46 for Multiplication of 4×4 Matrices. _arXiv_ (2014). [arXiv:1412.1687][S14]
- A. V. Smirnov. On the Approximate Bilinear Algorithms for Multiplication of N × N and N × 2 Matrices (2016), Theorem 2. [Paper][S16]
- A. A. Nazarov and A. V. Smirnov. Complexity of Approximate Multiplication of 2×n and n×4 Matrices. _Moscow University Journal, Series 15. Computational Mathematics and Cybernetics_ (2023), no. 2, 23–30. [Journal][NS23]
- A. Sedoglavic and A. V. Smirnov. The Tensor Rank of 5×5 Matrices Multiplication Is Bounded by 98 and Its Border Rank by 89. _ISSAC_ (2021), 345–351. [arXiv:2101.12568][SS21]
- Companion table to _Fast and Stable Arbitrary Precision Approximate Matrix Multiplication_. [Stored bounds][APA]

[S13]: https://doi.org/10.1134/S0965542513120129 "Smirnov (2013), Table 1"
[NS23]: https://vestnikcmc.ru/articles/article/20944/ "Nazarov and Smirnov (2023), the 6n bound for 2×n×4"
[S16]: https://www.researchgate.net/publication/308992223_On_the_Approximate_Bilinear_Algorithms_for_Multiplication_of_N_x_N_and_N_x_2_Matrices "Smirnov (2016), Theorem 2"
[APA]: https://github.com/nliskij/border-rank/blob/951100a5ed9c417e0a1417f6df35cdbaf6401a8c/README.md#stored-bounds "Companion table to Fast and Stable Arbitrary Precision Approximate Matrix Multiplication"
[SS21]: https://arxiv.org/html/2101.12568 "Sedoglavic and Smirnov (2021), §4"
[S14]: https://arxiv.org/abs/1412.1687 "Smirnov (2014), the 46-term algorithm"
