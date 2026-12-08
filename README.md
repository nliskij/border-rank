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

| Size | Exact rank | Our border rank | Previous best border rank | Construction |
|---|---:|---:|---:|---|
| (2,3,3) | 15 | [14](border_rank/2x3x3/m233-br14-dg/) | 14 | DG limit |
| (2,3,6) | 30 | [28](border_rank/2x3x6/m236-br28-dg/) | 28 | DG limit |
| (2,3,7) | 35 | 32 | 32 | 2x3x3 (14) + 2x3x4 (18) |
| (2,4,4) | 26 | [24](border_rank/2x4x4/m244-br24-dg/) | 24 | DG limit |
| (2,4,5) | 32 | [29](border_rank/2x4x5/m245-br29-dg/) | 30 | DG limit |
| (2,4,6) | 39 | [36](border_rank/2x4x6/m246-br36-dg/) | 36 | DG limit |
| (2,4,7) | 45 | 42 | 42 | 2x4x2 (13) + 2x4x5 (29) |
| (2,4,8) | 51 | 47 | 48 | 2x4x3 (18) + 2x4x5 (29) |
| (2,4,9) | 58 | [53](border_rank/2x4x9/m249-br53-sum/) | 54 | 2x4x4 (24) + 2x4x5 (29) |
| (2,4,10) | 64 | [58](border_rank/2x4x10/m2410-br58-sum/) | 60 | 2x4x5 (29) + 2x4x5 (29) |
| (2,5,5) | 40 | [37](border_rank/2x5x5/m255-br37-dg/) | 39 | DG limit |
| (2,5,6) | 47 | [45](border_rank/2x5x6/m256-br45-dg/) | 46 | DG limit |
| (2,5,7) | 55 | 52 | 53 | 2x5x3 (23) + 2x5x4 (29) |
| (2,5,8) | 63 | [58](border_rank/2x5x8/m258-br58-sum/) | 60 | 2x5x4 (29) + 2x5x4 (29) |
| (2,5,9) | 72 | [66](border_rank/2x5x9/m259-br66-sum/) | 69 | 2x5x4 (29) + 2x5x5 (37) |
| (2,5,10) | 79 | [74](border_rank/2x5x10/m2510-br74-sum/) | 76 | 2x5x4 (29) + 2x5x6 (45) |
| (2,6,6) | 56 | 55 | 55 | 2x2x6 (19) + 2x4x6 (36) |
| (2,6,7) | 66 | [64](border_rank/2x6x7/m267-br64-sum/) | 64 | 2x6x3 (28) + 2x6x4 (36) |
| (2,6,8) | 75 | [72](border_rank/2x6x8/m268-br72-sum/) | 72 | 2x6x4 (36) + 2x6x4 (36) |
| (2,6,9) | 86 | [81](border_rank/2x6x9/m269-br81-sum/) | 82 | 2x6x4 (36) + 2x6x5 (45) |
| (2,7,7) | 76 | 74 | 74 | 2x2x7 (22) + 2x5x7 (52) |
| (2,7,8) | 88 | 83 | 84 | 2x3x8 (36) + 2x4x8 (47) |
| (3,3,5) | 36 | [33](border_rank/3x3x5/m335-br33-dg/) | 34 | DG limit |
| (3,3,6) | 40 | [39](border_rank/3x3x6/m336-br39-dg/) | 39 | DG limit |
| (3,3,7) | 49 | [47](border_rank/3x3x7/m337-br47-dg/) | 47 | DG limit |
| (3,3,8) | 55 | [53](border_rank/3x3x8/m338-br53-sum/) | 53 | 3x3x2 (14) + 3x3x6 (39) |
| (3,3,9) | 63 | 59 | 59 | 3x3x3 (20) + 3x3x6 (39) |
| (3,4,4) | 38 | [34](border_rank/3x4x4/m344-br34-dg/) | 35 | DG limit |
| (3,4,5) | 47 | [45](border_rank/3x4x5/m345-br45-dg/) | 45 | DG limit |
| (3,4,6) | 54 | 52 | 53 | 3x4x2 (18) + 3x4x4 (34) |
| (3,4,7) | 63 | [61](border_rank/3x4x7/m347-br61-sum/) | 62 | 3x4x3 (27) + 3x4x4 (34) |
| (3,4,8) | 73 | [68](border_rank/3x4x8/m348-br68-sum/) | 70 | 3x4x4 (34) + 3x4x4 (34) |
| (3,5,5) | 58 | [55](border_rank/3x5x5/m355-br55-dg/) | 57 | DG limit |
| (3,5,6) | 68 | [66](border_rank/3x5x6/m356-br66-sum/) | 67 | 3x5x3 (33) + 3x5x3 (33) |
| (3,5,7) | 79 | [78](border_rank/3x5x7/m357-br78-sum/) | 79 | 3x5x3 (33) + 3x5x4 (45) |
| (3,5,8) | 90 | [88](border_rank/3x5x8/m358-br88-sum/) | 89 | 3x5x3 (33) + 3x5x5 (55) |
| (3,6,6) | 80 | [78](border_rank/3x6x6/m366-br78-dg/) | 78 | DG limit |
| (3,6,8) | 108 | 104 | 106 | 1x1x2 (2) ⊗ 3x6x4 (52) |
| (3,7,7) | 111 | [108](border_rank/3x7x7/m377-br108-sum/) | 109 | 3x3x7 (47) + 3x4x7 (61) |
| (4,4,4) | 48 | [44](border_rank/4x4x4/m444-br44-dg/) | 46 | DG limit |
| (4,4,5) | 61 | [58](border_rank/4x4x5/m445-br58-sum/) | 59 | 2x4x5 (29) + 2x4x5 (29) |
| (4,4,6) | 73 | [68](border_rank/4x4x6/m446-br68-sum/) | 70 | 4x4x2 (24) + 4x4x4 (44) |
| (4,4,7) | 85 | [78](border_rank/4x4x7/m447-br78-sum/) | 81 | 4x4x3 (34) + 4x4x4 (44) |
| (4,5,5) | 76 | [74](border_rank/4x5x5/m455-br74-dg/) | 75 | DG limit |
| (4,5,6) | 90 | [87](border_rank/4x5x6/m456-br87-sum/) | 89 | 4x5x2 (29) + 4x5x4 (58) |
| (4,5,7) | 104 | [103](border_rank/4x5x7/m457-br103-sum/) | 104 | 4x5x2 (29) + 4x5x5 (74) |
| (4,5,8) | 118 | 115 | 118 | 4x2x8 (47) + 4x3x8 (68) |
| (4,6,6) | 105 | [98](border_rank/4x6x6/m466-br98-product/) | 98 | 2x2x2 (7) ⊗ 2x3x3 (14) |
| (4,6,7) | 123 | 120 | 122 | 4x2x7 (42) + 4x4x7 (78) |
| (6,6,9) | 225 | [196](border_rank/6x6x9/m669-br196-product/) | 196 | 2x3x3 (14) ⊗ 3x2x3 (14) |
| (6,7,9) | 264 | [250](border_rank/6x7x9/m679-br250-sum/) | 250 | 6x1x9 (54) + 6x6x9 (196) |
| (7,7,7) | 249 | [245](border_rank/7x7x7/m777-br245-dg/) | 249 | DG limit |
| (7,7,8) | 277 | [273](border_rank/7x7x8/m778-br273-dg/) | 277 | DG limit |
| (7,7,9) | 314 | [313](border_rank/7x7x9/m779-br313-sum/) | 313 | 1x7x9 (63) + 6x7x9 (250) |

All three rank columns give upper bounds in characteristic zero. Exact rank comes from the December 2026 [FMM catalogue](https://github.com/sedoglavic/fmm_digest/blob/master/fmm_sota.json).

Previous best border rank comes from the July 2026 comparison of exact algorithms in [Sedoglavic’s FMM catalogue](https://fmm.univ-lille.fr/) and the approximate algorithms cited below, including bounds derived by block sums and tensor products. For example, the previous bound of 313 for (7,7,9) is $14^2 + 54 + 63$, using the 14-term algorithm in Table 4 of Smirnov (2013).

- A. V. Smirnov. The Bilinear Complexity and Practical Algorithms for Matrix Multiplication. _Computational Mathematics and Mathematical Physics_ 53 (2013), 1781–1795. [DOI](https://doi.org/10.1134/S0965542513120129)
- A. V. Smirnov. A Bilinear Algorithm of Length 22 for Approximate Multiplication of 2×7 and 7×2 Matrices. _Computational Mathematics and Mathematical Physics_ 55 (2015), 541–545. [DOI](https://doi.org/10.1134/S0965542515040168)
- A. A. Nazarov and A. V. Smirnov. Complexity of Approximate Multiplication of 2×n and n×4 Matrices. _Moscow University Journal, Series 15. Computational Mathematics and Cybernetics_ (2023), no. 2, 23–30. [Journal](https://www.vestnikcmc.ru/en/articles/article/20944/)
- A. V. Smirnov. The Approximate Bilinear Algorithm of Length 46 for Multiplication of 4×4 Matrices. _arXiv_ (2014). [arXiv:1412.1687](https://arxiv.org/abs/1412.1687)
- A. Sedoglavic and A. V. Smirnov. The Tensor Rank of 5×5 Matrices Multiplication Is Bounded by 98 and Its Border Rank by 89. _ISSAC_ (2021), 345–351. [arXiv:2101.12568](https://arxiv.org/abs/2101.12568)
