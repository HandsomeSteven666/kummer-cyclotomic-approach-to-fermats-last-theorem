# Proof files and verification / 证明与复核入口

The dated [Chinese manuscript](KUMMER_PROOF_WORKING.md) is the source text.

1. **Independent rank two / 总秩二。** [Class-group bound and localization](research/FERMAT_BASE_CLASS_RANK_TWO_AND_CUP_SATURATION.md), [cup-product generation](research/FERMAT_RANK_TWO_CONTRADICTION_FROM_CYCLOTOMIC_CUP_GENERATION.md), [interpolation](research/FERMAT_INTERPOLATION_ACROSS_QUOTIENTS_AND_THE_CUP_WITH_P.md).
2. **Rank at most thirteen / 总秩十三。** [Explicit prime estimates](research/SECOND_CASE_POSITIVE_AND_NEGATIVE_RESIDUE_PRIMES_IN_THE_TWO_CLASS_GROUPS.md), [joint rank argument](research/SECOND_CASE_PROPORTIONAL_ODD_CLASSES_OF_THE_TWO_INTEGER_SIDES.md), [external inputs](research/LITERATURE_REVIEW.md#dedekind-erh-source-20261213).
3. **Finite integer range / 整数指数有限区间。** [Proof and data provenance](research/FERMAT_ALL_EXPONENTS_THROUGH_THE_HHO_RANGE.md), [certificate table](research/hho_four_geometric_classes.csv), [checker](research/verify_hho_four_geometric_classes.py). The full audit uses published external data; see the proof note.
4. **Cyclotomic-field windows / 圆分域有限窗口。** [Statements, proof and sources](research/FERMAT_INKERI_SEPARATE_PRIME_WITNESSES_AND_CYCLOTOMIC_FIELDS.md), [Python checker](research/verify_inkeri_kolyvagin_cyclotomic_certificates.py), which uses python-flint and sympy.
5. **Open / 未闭合。** [Remaining arithmetic gaps](OPEN_PROBLEMS.md). Finite arithmetic checks do not verify the entire proof.
