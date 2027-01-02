# Contribution: Lyle 2026 (`fmm-49-tensor-records-and-obstructions` `v1.0.1`)

**Source.** Wayde Lyle ([@waydelyle](https://github.com/waydelyle)), *Forty-Nine Exact Matrix Multiplication Tensor World Records, Two Pure-Ternary Records, and Cyclic Trace-Invariant and Mod-4 Obstruction Theorems* (2026):

- **Repository (MIT License):** https://github.com/waydelyle/fmm-49-tensor-records-and-obstructions
- **Immutable Release `v1.0.1`:** https://github.com/waydelyle/fmm-49-tensor-records-and-obstructions/releases/tag/v1.0.1 (commit `13dc82f37386299fbb5157e73528dca8877eb3e3`)
- **Zenodo Archive:** Version DOI [`10.5281/zenodo.25771784`](https://doi.org/10.5281/zenodo.25771784), Concept DOI [`10.5281/zenodo.25771783`](https://doi.org/10.5281/zenodo.25771783)
- **Zero overlap** with companion repository `waydelyle/fmm-ternary-records`.

## Scope and Live Catalog Comparison (`master` @ `3fdc31a`)

Every single one of the **51** exact non-commutative schemes in `v1.0.1` is a **strict live improvement** against `solven-eu/matmulcatalog` `master` (`3fdc31a`, checked across all symmetry permutations of `(n, m, p)` in `docs/catalog/d02.json..d32.json` and `references/catalogs/upstream-repo-ranks.json`):

- **49 global all-field records** (9 classic `<= 16`, 40 large `17..32`; ring distribution: `2 ZT`, `7 Z`, `25 Z[1/2]`, `15 Q`): every single shape strictly beats live MatMulCatalog across **all** tracked fields (`Q`, `Z`, `ZT`, `F2`) and `upstream-repo-ranks.json`, saving **-699 multiplications** against live `Q` ranks.
- **2 pure-ternary `ZT` records** (`max dim <= 16`):
  - `3x14x15:462` (`ZT`): strictly beats live MatMulCatalog across all fields (`Q`: `464 -> 462`, `-2`; `Z`/`ZT`/`F2`: `468 -> 462`, `-6`).
  - `6x15x15:867` (`ZT`): strictly beats live MatMulCatalog `Z`, `ZT`, and `F2` (`868 -> 867`, `-1`; live `Q = 859`).
- **Dropped shapes vs live `master`:** `0` (`51 / 51` qualify as strict live improvements).
- **Policy note:** Following MatMulCatalog's submodule separation (`solven-eu/matmulcatalog_schemes`) and 2026-12-22 pin-only policy, no raw coefficient matrices or submodule pointer changes are committed to `solven-eu/matmulcatalog`. Instead, this PR provides the `ImportContributedSchemes` provenance file (`lyle-2026-fmm-49.meta.json`), this contribution record, and a zero-dependency converter/verifier (`tools/import_lyle_2026_fmm49.py`) that materializes all 51 `SchemeIO`-formatted files directly from the immutable `v1.0.1` release with SHA-256 verification.

## 1. All 49 Global Records vs Live `solven-eu/matmulcatalog` (`3fdc31a`)

| Shape | New Rank | Ring | Proven `fields[]` | `zt` | Live `Q` | Live `Z` | Live `ZT` | Live `F2` | Gain (vs `Q`) | Brent Eqs | Canonical Filename (`ImportContributedSchemes`) |
|---|---:|---|---|---|---:|---:|---:|---:|---:|---:|---|
| `<4,11,13>` | **395** | `Z[1/2]` | `F3,Q,R,C` | `false` | 396 | 399 | 401 | 399 | **-1** | 327,184 | `4x11x13-r395-lyle_2026-aa273f1.json` |
| `<4,12,17>` | **546** | `Z[1/2]` | `F3,Q,R,C` | `false` | 550 | 561 | - | 561 | **-4** | 665,856 | `4x12x17-r546-lyle_2026-d71b120.json` |
| `<4,12,18>` | **576** | `Z[1/2]` | `F3,Q,R,C` | `false` | 580 | 584 | - | 584 | **-4** | 746,496 | `4x12x18-r576-lyle_2026-c379360.json` |
| `<4,12,31>` | **980** | `Z` | `F2,F3,Z,Q,R,C` | `false` | 990 | 990 | - | 990 | **-10** | 2,214,144 | `4x12x31-r980-lyle_2026-e6f8a89.json` |
| `<5,7,14>` | **346** | `ZT` | `F2,F3,Z,Q,R,C` | `true` | 349 | 351 | 351 | 351 | **-3** | 240,100 | `5x7x14-r346-lyle_2026-2a9a2d9.json` |
| `<5,9,21>` | **633** | `Z[1/2]` | `F3,Q,R,C` | `false` | 639 | 658 | - | 658 | **-6** | 893,025 | `5x9x21-r633-lyle_2026-230b3ad.json` |
| `<5,9,22>` | **662** | `Z[1/2]` | `F3,Q,R,C` | `false` | 667 | 694 | - | 694 | **-5** | 980,100 | `5x9x22-r662-lyle_2026-3cf6c04.json` |
| `<5,9,23>` | **690** | `Z[1/2]` | `F3,Q,R,C` | `false` | 697 | 725 | - | 725 | **-7** | 1,071,225 | `5x9x23-r690-lyle_2026-bd86e8e.json` |
| `<5,10,17>` | **581** | `Z[1/2]` | `F3,Q,R,C` | `false` | 584 | 586 | 586 | 586 | **-3** | 722,500 | `5x10x17-r581-lyle_2026-ec07a9e.json` |
| `<5,11,17>` | **636** | `Z[1/2]` | `F3,Q,R,C` | `false` | 640 | 654 | - | 654 | **-4** | 874,225 | `5x11x17-r636-lyle_2026-a3d656f.json` |
| `<5,13,15>` | **667** | `Z[1/2]` | `F3,Q,R,C` | `false` | 671 | 675 | 675 | 675 | **-4** | 950,625 | `5x13x15-r667-lyle_2026-1db08b7.json` |
| `<5,13,17>` | **750** | `Z[1/2]` | `F3,Q,R,C` | `false` | 754 | 764 | - | 764 | **-4** | 1,221,025 | `5x13x17-r750-lyle_2026-2d5aef2.json` |
| `<5,13,27>` | **1165** | `Q` | `Q,R,C` | `false` | 1174 | 1192 | - | 1192 | **-9** | 3,080,025 | `5x13x27-r1165-lyle_2026-7cbf252.json` |
| `<5,14,20>` | **932** | `Z[1/2]` | `F3,Q,R,C` | `false` | 942 | 980 | - | 980 | **-10** | 1,960,000 | `5x14x20-r932-lyle_2026-fe5a83e.json` |
| `<5,14,27>` | **1243** | `Q` | `Q,R,C` | `false` | 1258 | 1310 | - | 1310 | **-15** | 3,572,100 | `5x14x27-r1243-lyle_2026-76b7e7f.json` |
| `<5,15,29>` | **1407** | `Z[1/2]` | `F3,Q,R,C` | `false` | 1417 | 1449 | - | 1449 | **-10** | 4,730,625 | `5x15x29-r1407-lyle_2026-73c0af4.json` |
| `<5,15,30>` | **1438** | `Z[1/2]` | `F3,Q,R,C` | `false` | 1450 | 1497 | - | 1497 | **-12** | 5,062,500 | `5x15x30-r1438-lyle_2026-500bcb0.json` |
| `<5,16,16>` | **863** | `Q` | `Q,R,C` | `false` | 865 | 865 | 868 | 865 | **-2** | 1,638,400 | `5x16x16-r863-lyle_2026-d08d244.json` |
| `<5,20,32>` | **2052** | `Q` | `Q,R,C` | `false` | 2068 | 2070 | - | 2070 | **-16** | 10,240,000 | `5x20x32-r2052-lyle_2026-d1a0ce2.json` |
| `<5,21,24>` | **1609** | `Q` | `F3,Q,R,C` | `false` | 1624 | 1678 | - | 1678 | **-15** | 6,350,400 | `5x21x24-r1609-lyle_2026-f25f77c.json` |
| `<6,8,17>` | **536** | `Q` | `Q,R,C` | `false` | 541 | 548 | - | 548 | **-5** | 665,856 | `6x8x17-r536-lyle_2026-3c67ff2.json` |
| `<6,8,21>` | **655** | `Z[1/2]` | `F3,Q,R,C` | `false` | 659 | 674 | - | 674 | **-4** | 1,016,064 | `6x8x21-r655-lyle_2026-0553345.json` |
| `<6,9,23>` | **772** | `Z[1/2]` | `F3,Q,R,C` | `false` | 780 | - | - | 819 | **-8** | 1,542,564 | `6x9x23-r772-lyle_2026-8d1f4cd.json` |
| `<6,11,22>` | **912** | `Z[1/2]` | `F3,Q,R,C` | `false` | 916 | 959 | - | 959 | **-4** | 2,108,304 | `6x11x22-r912-lyle_2026-9e01e52.json` |
| `<7,9,13>` | **559** | `ZT` | `F2,F3,Z,Q,R,C` | `true` | 560 | 563 | 563 | 563 | **-1** | 670,761 | `7x9x13-r559-lyle_2026-16d5656.json` |
| `<7,9,20>` | **812** | `Q` | `Q,R,C` | `false` | 816 | 858 | - | 858 | **-4** | 1,587,600 | `7x9x20-r812-lyle_2026-e93c671.json` |
| `<7,9,21>` | **847** | `Q` | `Q,R,C` | `false` | 859 | 900 | - | 900 | **-12** | 1,750,329 | `7x9x21-r847-lyle_2026-b1cbc00.json` |
| `<7,9,22>` | **890** | `Q` | `Q,R,C` | `false` | 898 | 935 | - | 935 | **-8** | 1,920,996 | `7x9x22-r890-lyle_2026-4e1fba5.json` |
| `<7,9,23>` | **931** | `Z[1/2]` | `F3,Q,R,C` | `false` | 939 | 999 | - | 999 | **-8** | 2,099,601 | `7x9x23-r931-lyle_2026-2c7d974.json` |
| `<7,11,17>` | **861** | `Z[1/2]` | `F3,Q,R,C` | `false` | 866 | 889 | - | 889 | **-5** | 1,713,481 | `7x11x17-r861-lyle_2026-7a328ec.json` |
| `<7,12,16>` | **870** | `Q` | `Q,R,C` | `false` | 872 | 876 | 876 | 876 | **-2** | 1,806,336 | `7x12x16-r870-lyle_2026-3003423.json` |
| `<7,12,17>` | **930** | `Z[1/2]` | `F3,Q,R,C` | `false` | 932 | 943 | - | 943 | **-2** | 2,039,184 | `7x12x17-r930-lyle_2026-947a88d.json` |
| `<7,13,17>` | **1014** | `Z[1/2]` | `F3,Q,R,C` | `false` | 1023 | 1025 | - | 1025 | **-9** | 2,393,209 | `7x13x17-r1014-lyle_2026-a8a10bb.json` |
| `<7,13,18>` | **1057** | `Z[1/2]` | `F3,Q,R,C` | `false` | 1064 | 1070 | 1070 | 1070 | **-7** | 2,683,044 | `7x13x18-r1057-lyle_2026-0df0cd0.json` |
| `<7,13,27>` | **1550** | `Q` | `Q,R,C` | `false` | 1571 | 1633 | - | 1633 | **-21** | 6,036,849 | `7x13x27-r1550-lyle_2026-f946e57.json` |
| `<8,10,26>` | **1294** | `Q` | `Q,R,C` | `false` | 1317 | 1317 | - | 1317 | **-23** | 4,326,400 | `8x10x26-r1294-lyle_2026-f34d2f2.json` |
| `<8,10,27>` | **1332** | `Q` | `Q,R,C` | `false` | 1362 | 1377 | - | 1377 | **-30** | 4,665,600 | `8x10x27-r1332-lyle_2026-306e183.json` |
| `<8,10,29>` | **1446** | `Q` | `Q,R,C` | `false` | 1462 | 1483 | - | 1483 | **-16** | 5,382,400 | `8x10x29-r1446-lyle_2026-33a3342.json` |
| `<8,10,30>` | **1488** | `Q` | `Q,R,C` | `false` | 1498 | 1524 | - | 1524 | **-10** | 5,760,000 | `8x10x30-r1488-lyle_2026-033c30b.json` |
| `<8,11,14>` | **796** | `Z[1/2]` | `F3,Q,R,C` | `false` | 798 | 804 | 804 | 804 | **-2** | 1,517,824 | `8x11x14-r796-lyle_2026-0d7e8f1.json` |
| `<8,14,17>` | **1200** | `Z[1/2]` | `F3,Q,R,C` | `false` | 1206 | 1230 | - | 1230 | **-6** | 3,625,216 | `8x14x17-r1200-lyle_2026-d680d39.json` |
| `<9,11,13>` | **830** | `Z[1/2]` | `F3,Q,R,C` | `false` | 831 | 833 | 833 | 833 | **-1** | 1,656,369 | `9x11x13-r830-lyle_2026-73b2edc.json` |
| `<9,13,13>` | **972** | `Z[1/2]` | `F3,Q,R,C` | `false` | 977 | 986 | 986 | 986 | **-5** | 2,313,441 | `9x13x13-r972-lyle_2026-3f8aadf.json` |
| `<10,11,20>` | **1380** | `Z` | `F2,F3,Z,Q,R,C` | `false` | 1390 | 1390 | 1398 | 1390 | **-10** | 4,840,000 | `10x11x20-r1380-lyle_2026-e2a6fb2.json` |
| `<10,14,17>` | **1494** | `Z` | `F2,F3,Z,Q,R,C` | `false` | 1502 | 1502 | - | 1502 | **-8** | 5,664,400 | `10x14x17-r1494-lyle_2026-b1e0eaa.json` |
| `<10,14,23>` | **1976** | `Z` | `F2,F3,Z,Q,R,C` | `false` | 1988 | 1990 | 1990 | 1990 | **-12** | 10,368,400 | `10x14x23-r1976-lyle_2026-9327005.json` |
| `<10,14,26>` | **2197** | `Z` | `F2,F3,Z,Q,R,C` | `false` | 2226 | 2233 | 2233 | 2233 | **-29** | 13,249,600 | `10x14x26-r2197-lyle_2026-9130e3c.json` |
| `<14,28,32>` | **6896** | `Z` | `F2,F3,Z,Q,R,C` | `false` | 6928 | - | - | 7228 | **-32** | 157,351,936 | `14x28x32-r6896-lyle_2026-640a43f.json` |
| `<21,21,32>` | **7416** | `Z` | `F2,F3,Z,Q,R,C` | `false` | 7687 | - | - | 8062 | **-271** | 199,148,544 | `21x21x32-r7416-lyle_2026-3a00131.json` |

## 2. Two Pure-Ternary (`ZT`) Records vs Live `solven-eu/matmulcatalog` (`3fdc31a`)

| Shape | New Rank | Ring | Proven `fields[]` | `zt` | Live `Q` | Live `Z` | Live `ZT` | Live `F2` | Gain (vs `ZT` / `Q`) | Brent Eqs | Canonical Filename (`ImportContributedSchemes`) |
|---|---:|---|---|---|---:|---:|---:|---:|---|---:|---|
| `<6,15,15>` | **867** | `ZT` | `F2,F3,Z,Q,R,C` | `true` | 859 | 868 | 868 | 868 | **-1** (Q=859) | 1,822,500 | `6x15x15-r867-lyle_2026-6680cbc.json` |
| `<3,14,15>` | **462** | `ZT` | `F2,F3,Z,Q,R,C` | `true` | 464 | 468 | 468 | 468 | **-6** / **-2** | 396,900 | `3x14x15-r462-lyle_2026-1a6a497.json` |

## 3. Pinned `v1.0.1` Source Paths and SHA-256 Checksums

<details>
<summary>All 51 pinned files at commit 13dc82f37386299fbb5157e73528dca8877eb3e3</summary>

| Format | Rank | Path in `v1.0.1` | Raw SHA-256 | JSON SHA-256 | `SchemeIO` Content Hash |
|---|---:|---|---|---|---|
| `4x11x13` | 395 | `certificates/global_49/4x11x13_m395_Z12.json.gz` | `a8cd1f7bc1bc08f1b41f08dc13d0c78b565de2ad03e3a7e0df41bfff7f4599c9` | `7114fb82be7d91e45b5afc1220394f9a0ec724a108c09763f3b8b29a197e674d` | `aa273f16bf3a0abeb55f182d0c7bc3aa7af4a0f46775886e86732604af77e425` |
| `4x12x17` | 546 | `certificates/global_49/4x12x17_m546_Z12.json.gz` | `123c2b32ec46ed72e388044d0b5c505b790ca9574fe1301e6e935287781e2f89` | `eed380adf6f55e71a4418564750c933627ba31963dfa0388bebcf1841131a4d0` | `d71b120f29a15dc6603d662169d2ebf055d8f1f6be292e360674b0008ede2797` |
| `4x12x18` | 576 | `certificates/global_49/4x12x18_m576_Z12.json.gz` | `1a47e3d634785e46295d259f240fc1d5b2169f263953dc6c0f47dfd37bc16fb0` | `98be320b634de48e154839c6c6104f8d52892dabd0181ebd36275c5effc4a97e` | `c3793606143e5602a4f70b6d5af42dd14d8b178f0d0bfbfce7c8acd684816ae1` |
| `4x12x31` | 980 | `certificates/global_49/4x12x31_m980_Z.json.gz` | `10a6ca7e11f42ade9cd9de6d29c81ec22f3dc8b677c8b4151d02e9ee9aaba95e` | `25f6be3da615a266dacb42b9a485296cc142b1bca380657607a33d4967ccecee` | `e6f8a89af0f1847489b367b9ac3e61014ff0fe17fd7800edc407aa0de4c42414` |
| `5x7x14` | 346 | `certificates/global_49/5x7x14_m346_ZT.json.gz` | `0cce703c247400e9964e78a4ba030e9bedde712379caf06fde8deecedb692008` | `16d7001650a49ac4b1f6b2a6f955eaa7560a7badef9736ed4cfb1f468ca2cd00` | `2a9a2d92d45ce5da7e21b246a9b3afadd430b3d9c3f0cdd66ac992660152a397` |
| `5x9x21` | 633 | `certificates/global_49/5x9x21_m633_Z12.json.gz` | `e287d8420a4b09335c9f89ae38d970dcd725d8ad520d584fce3ce6076a021307` | `7036b0f0d7c18c81b310e5099abf5c454a6337ce4efd2a20a6862269465e23b3` | `230b3adbee70574c68077ee1a94b6d04bac17587c7eff29e818a3fa00c57ee19` |
| `5x9x22` | 662 | `certificates/global_49/5x9x22_m662_Z12.json.gz` | `fd129d49ae96e245f4805c0b4c5d745f6061870fbba6f0d3eee18294e264facc` | `b346f564b547048444809d64b8fb80e7ae49e806c32845919d55be33d76a9ce9` | `3cf6c04669d73625f0e250bcfa0a8ccdb133fe7f01679cfec329e01599424b7e` |
| `5x9x23` | 690 | `certificates/global_49/5x9x23_m690_Z12.json.gz` | `d8dee13e7b19210532cd3d8af474b6f617f8e7658651486d28b121e7e6e59ec9` | `2f95df7070c64d64d07ab05d6c9a15dde09a0adc0ac94fafaf595a71ffc02d7a` | `bd86e8e962310a5c427d0019ee8de2f8d12da839c017e2e569419ea8d6417f2d` |
| `5x10x17` | 581 | `certificates/global_49/5x10x17_m581_Z12.json.gz` | `d1fbed5b54aeeb4eaace82282d48ecda52ab191200d90ba4fbfd74e00c67f7dc` | `d232ec4f946ac5a96b59853806d1622ae20393f6bca001291b03c285f68ecf1c` | `ec07a9e90309be040beaaee6a86e09e824219c7bc4d1a1a787a1c455aa628b1c` |
| `5x11x17` | 636 | `certificates/global_49/5x11x17_m636_Z12.json.gz` | `e7f23d76f187076b1574730679a52ec695c1fd61dc0c3e7bb508ac0607704020` | `3da020469d039328447105fb5db907f5fbb3063c0002324ffc61401311a44e64` | `a3d656fda2a4d5aa37b94184afd02c09fd1e9f54ed4dedc2353451858b157213` |
| `5x13x15` | 667 | `certificates/global_49/5x13x15_m667_Z12.json.gz` | `21a3238998bc0bd32223f44035b5cc4bcb23add1a5d84d70696b03112a13edc3` | `39a328f9f3472c4a3fa88c723f800ccc732145926f0f87f026ab55d66a4da132` | `1db08b704a29fca8559562c39f96c2b824cf726245e95c007b1d58e4e9e4cff2` |
| `5x13x17` | 750 | `certificates/global_49/5x13x17_m750_Z12.json.gz` | `47daaf765828bdbe0e1972e42677747e3206ad502117e660dd839f13611f7958` | `e79a5ce7b58989a4ed0a66b458c77a2882d28f2d4cd198c28dab973ee566e451` | `2d5aef2d322e1a957e0fdc1dab0b1f7df59d6600dd4729f765d0d02efe8746f3` |
| `5x13x27` | 1165 | `certificates/global_49/5x13x27_m1165_Q.json.gz` | `52d2c276e72231ee1101bc2bbda60def6fe8286618e77a122cd0ded71a746e5c` | `ffacde7838bf2c983975c281c466a667d64693ce34fc2f942551346459634b04` | `7cbf252d90fd858ed98c9dc6247078cb5f66275a51bb0dd2022f333aac3c8271` |
| `5x14x20` | 932 | `certificates/global_49/5x14x20_m932_Z12.json.gz` | `a0876edc093d468bcd19e656450816b6d7920dc68b66ca9299097ca46cb313b1` | `8d9bd83d1158828ec29ad4a4e6b4f86442de14062f35ee69b92c3a92eed40f16` | `fe5a83e7b103a470a0cacb643500d98301fd26384d74f9090320306bfdf4cef4` |
| `5x14x27` | 1243 | `certificates/global_49/5x14x27_m1243_Q.json.gz` | `5b26f59c5e4af116092f2d5040fe3cda3d169a7c1c88c2b7082f3b47c5428d7d` | `8c440dd0c5e68726cfe564e768175c9914006accd283acc9487394c401e79666` | `76b7e7fea32168ebbc062a9dfd92f2a65b0944b9f6ce74c6a91c48a55cd9e705` |
| `5x15x29` | 1407 | `certificates/global_49/5x15x29_m1407_Z12.json.gz` | `967f0e47b83a134a0c14ad2655dcfeac2bb5faefd10cd37714272409ce7fac6b` | `0e3225d935adea7c6b8e9d88b25a0ac8e759448d760e2ceb2a7ae08f5d9fd88d` | `73c0af4778145af282d2fd297ed6d5bfecdd20ca0a0bd1b8277d82874e0fb9b8` |
| `5x15x30` | 1438 | `certificates/global_49/5x15x30_m1438_Z12.json.gz` | `304c7f6839e63a447c6a9e6e4a6d0c991d14a06c0441930d405682df3e1fb3bb` | `0164f3b2e71a8d5681b72a867d72978c9946c170a7a23053d748f8c809581837` | `500bcb022296c76458e750d9529318eb00bc82454026d8772861938ced10fa7d` |
| `5x16x16` | 863 | `certificates/global_49/5x16x16_m863_Q.json.gz` | `19bc0000f1255017d3272fa4a08c1a61249643d0d8f81b00ed1152e348dae328` | `ebacc35a9ec4a710efd8d80e885764abdc06c8207b290983c4e78d244f74ee1f` | `d08d2441480972b8537423297ecc3e96c3f77b1e1b752199416175616ec2ba5d` |
| `5x20x32` | 2052 | `certificates/global_49/5x20x32_m2052_Q.json.gz` | `9a1d91a861d24de7e425193d8ffcb4dff4900095b649a6bad37eb07ab161f59c` | `7aedaf6c2b15525e374f44f1c52aae011bb936fde4bbdcbb4d54f6fe599094ba` | `d1a0ce226ca7be62f36960b317bcad484d5c6280215a038b9b3f6d8d18b66e34` |
| `5x21x24` | 1609 | `certificates/global_49/5x21x24_m1609_Q.json.gz` | `677d4cbe313f1fd8f8ad418d75939e16d63ed2d7d38c02f4866a894336970045` | `88894a06db115dfca2bb459a2b1e4dfb09928eaaeac759e1f8508c87fe667b75` | `f25f77c944c98124e65af60ecd8d754d5471cffa918581cac5ce35aa55b16d66` |
| `6x8x17` | 536 | `certificates/global_49/6x8x17_m536_Q.json.gz` | `f16c3b645647b0451ec157321a88f63be97c1f7a15f466a5a4f3133b046035fb` | `55675486424160fb8f054e39fc402420555be9a53829ebdf90e5515ce341f22f` | `3c67ff29c8db0c9a9754dc17edbf8fd5f99e89e5b22245208d377dd424de95a3` |
| `6x8x21` | 655 | `certificates/global_49/6x8x21_m655_Z12.json.gz` | `d1bb9e0d460a0daf33b5a39861f2ad551186b2631933ede4c773663dc6fdfff1` | `9cbaa9196cfa3b83f8390c7e0ce21ece6a929bac28430d76aa19a9edefff31d7` | `05533456400fd1268cbb551123ccc4ba2d73c4a421c2c4e1bc522ddbbc0658c5` |
| `6x9x23` | 772 | `certificates/global_49/6x9x23_m772_Z12.json.gz` | `87e42ef3eff1d2ba687ede0f735115a015a4f5ed561e581abfa306d47e89ad55` | `6ec86c2fc76b5f4ba81a83d9d2ce7d76adb286046962958d29ad83ba4d9da851` | `8d1f4cda0ebd046eb3a4cc09c71c3f650fad4124c8b087a9a60c5ab3a0f252c4` |
| `6x11x22` | 912 | `certificates/global_49/6x11x22_m912_Z12.json.gz` | `b80f05be36dbcdadf6a00e10fb2bb87cb8844f334b6c0af2bf22a790abd77ab6` | `0bb2ce1e355dec0397ac28eb4f1c7e9321cdeff08602c7ae58b6e1eb370b365a` | `9e01e52baa8c3cf857ac8cdf560e4b2e687eeff818405d6f76cc9c637d096ee4` |
| `7x9x13` | 559 | `certificates/global_49/7x9x13_m559_ZT.json.gz` | `5b24db65367903883a2380961057248908fcf95d3f11740b8d83d1fca3f845d0` | `9dbd24dae322fab18ba7207a4a01a6c8d7bb6824ea2c519ec1302886427a0a57` | `16d565622a78f7dd3f5c73a3ae59a32768920f08783904759268b441fb21ae3a` |
| `7x9x20` | 812 | `certificates/global_49/7x9x20_m812_Q.json.gz` | `8e76585635fbc44b46b49ee6566869c702fe9a677fa513f0fbafc1ccf2fc738a` | `cd4a66531ded74a24f7d5377828ac6eddeacd96166bb68128ca69dcb94bd45c9` | `e93c671490b04fe3719c91613078cf38319fd3973b85b33785a2b286a9d39045` |
| `7x9x21` | 847 | `certificates/global_49/7x9x21_m847_Q.json.gz` | `019ab50778bc4405d4ffaa6004caa77f6e958b34e19b19567b31f5f8d61e6295` | `f23e21f797b1bcf61d37571b46d230c4240994da7ace6d570a7c4fbd92d779e0` | `b1cbc00cba4df7347c959762ce8240aae1ee419715317a47015ab1e43cfb30a1` |
| `7x9x22` | 890 | `certificates/global_49/7x9x22_m890_Q.json.gz` | `6829109c3bb503a185304c33236b921cf372be0e046cc7b09048b9e2f97576fb` | `94749e5a6e756d1f565d3e1d2ccde2ba20269f2cadba18f2cc1012c85ca977bc` | `4e1fba57abeba223f62768e838d89a41b68e785788bb38dd21b8c48fea11076c` |
| `7x9x23` | 931 | `certificates/global_49/7x9x23_m931_Z12.json.gz` | `b1e4f8e699ae3740da30a69cb57a950179918ae35b1461ead1461e7020654f93` | `ee0b0ee7df104ba2e73878884cca6c7c3f457c4cc3426173bda988ddd78a4ad8` | `2c7d974bb41c802b0c5b3aff09316f2925dada7368df33f9c8ae07a868aa90e6` |
| `7x11x17` | 861 | `certificates/global_49/7x11x17_m861_Z12.json.gz` | `ff000c9533021e26406bd39f42d68f45fe0401299a558e6b5c6fcd4457a10f0e` | `ea172c9753365a728da5d8239d85def52b95bb83404a5c1b42f28f05668107f6` | `7a328ec7fa6654a943736e6aaa149a0e8ce7987114a7c64ee043f6fc99dffffe` |
| `7x12x16` | 870 | `certificates/global_49/7x12x16_m870_Q.json.gz` | `43aa268ab7c928efee4a2cb25309046aa804e7b69a1d8c505d8a7c4556367f38` | `de23e6b594d316b63addbc75724440e723f5c1f42b162c5c0069854176bce988` | `3003423905dd63c216c40b4861558f988e6f29fbae75faf5cbeb0fddb2cbc78b` |
| `7x12x17` | 930 | `certificates/global_49/7x12x17_m930_Z12.json.gz` | `3e35178cf9056ae4b689f4872d1f6c0ba7a16842f9135f49687bd76ed8cb647c` | `1460180f0f0d46c852ca1c43a706c34d04cb3afcb30512754153a3f478a5b38b` | `947a88dd04428443c988c89d27a41130a9ae71b3cbe4933d6a37cf9cb13d285d` |
| `7x13x17` | 1014 | `certificates/global_49/7x13x17_m1014_Z12.json.gz` | `54ace9a4b72b6dc27a61f7232aa7feea3f827ec40c79877b609ffb0c630dca4a` | `a0d9559a286ebedbb172da84348bb39017f79b1bb7599a3e499ea3c85d2da8f8` | `a8a10bb44d60227d8bec55ce7e7dbf1c618a16d0d0cf97b6118cc25c5f8a3256` |
| `7x13x18` | 1057 | `certificates/global_49/7x13x18_m1057_Z12.json.gz` | `87d0a59aa6e14a8cfb1a2a7ca3fafbe1ab2e5159d043515d11c168d885294af3` | `f74edebe9e13ed0685519a65386d2e2b7c32f05ce777adb172c0d637c071ca8f` | `0df0cd097005b219d1a4154100726d706d943f0eca6db3e8bddc2dcb14375ea4` |
| `7x13x27` | 1550 | `certificates/global_49/7x13x27_m1550_Q.json.gz` | `e8dcdd3a84a21a90e8c21b192eb40e9e54e3c271986f6fc688d9f54d9b3999bc` | `d5fd9b347c0f3dc86b788033d47a9654088e275f4d0d97fbe48585cb2d94aad1` | `f946e57578be73748dec9e9817bda8f36b401d88587b4e02f37dbe02a91d26e8` |
| `8x10x26` | 1294 | `certificates/global_49/8x10x26_m1294_Q.json.gz` | `f2ce865f2e3ecd8cb3f4ddd74d3eee46aa0957916208d3f1dd030a1610edeee9` | `d0ff45c67cff53bd4a5d58d989a941b5b7bcf51970bafc6e1fe7a9dde3422b40` | `f34d2f2184433da37227919638f0d73e45c6871c41dd50b60f30b1d16fee6220` |
| `8x10x27` | 1332 | `certificates/global_49/8x10x27_m1332_Q.json.gz` | `240ec00f19567849c58a347a9d8b66f855a289cd2c169042ed71c63434613776` | `47b25652abb9575fc17f86b361c61ba9a0b7d5318fbf03e30131f8dbb32e014a` | `306e1838289cd933fb83795b8eac8cfde93ff5e4786c0d3785fd8796bfa4c253` |
| `8x10x29` | 1446 | `certificates/global_49/8x10x29_m1446_Q.json.gz` | `3183181576e048579f7d129e2d20d9d383b930b9168f12d7a769d1bf3531685e` | `81ac411a7949e5a6f9de2b019a02f64f4cee853313e2e51a654505b017629b8d` | `33a33421c16bbe0665b334ea732b387b7dcd73181c55ac5ffac559740a3e90c5` |
| `8x10x30` | 1488 | `certificates/global_49/8x10x30_m1488_Q.json.gz` | `b785401df972e2b27357c200d588c4cd0fd1e487344448dcd6fb62eb64f0b089` | `42fac871b16822e3559174887483e6460485f624b173ea4aa2891e6b9ccecae9` | `033c30b9bef60c42a88c240ec994fd3897be6abc031a29ce9957c4c56225bfeb` |
| `8x11x14` | 796 | `certificates/global_49/8x11x14_m796_Z12.json.gz` | `c7f490dfdb942515f573e060a9036bb690febb67bfe9d23072312a6b563958b8` | `a13eeba5502dd01aedcc049f6969ce582a026b1e857dd4fe167e44c89c090a54` | `0d7e8f14a71491fc91f62c1c99c5246e91ac9cf39fb78e40f17695324fd0c49e` |
| `8x14x17` | 1200 | `certificates/global_49/8x14x17_m1200_Z12.json.gz` | `a65af35e3f87e02968ea025560f5b5c12a34fe1c38923717cd5eb4dc39a00f65` | `40bc628c7f3b7a670220cd5c567ed5fe47b4564c057cb6109030a35b8bf64f9b` | `d680d39b5ebe2e786442d663c2a4165523776939632507c966943df0a7d065f8` |
| `9x11x13` | 830 | `certificates/global_49/9x11x13_m830_Z12.json.gz` | `7459c48cbae1d4f8a3e738deffc15bcd5bfc741011b9f6026c2178b0300ca07d` | `6171faf80a7d104975c411646089cb91d54385ca275ad06a767bdfb6f45cd1af` | `73b2edc3edab25b9bd126508db9dabe80953840643509cdf8468766b58d71c44` |
| `9x13x13` | 972 | `certificates/global_49/9x13x13_m972_Z12.json.gz` | `65b3a1a65814a3594b0d0ad9ca46fc1e4dfea33da12415fc290c1a0607fcd34f` | `a7143b4fc7074e19032f53f5c7cdc240013cf569e4d49b28c4585fb14ced0218` | `3f8aadff2e4185dbffc6da88d7d84bf8fd9d2432310b4c4f5431d0e13cbf9673` |
| `10x11x20` | 1380 | `certificates/global_49/10x11x20_m1380_Z.json.gz` | `787560a51fcb82c80107896ec3661a346514154758c3217e1c8cbde0e2f848a5` | `5bad2dcd090643bf35dba3dd65fdfe927ccef84602cbdc1891ce8f634d718888` | `e2a6fb20aa7d73bafd61c1007937930a0d06de80d488bac5bac376d5f1f33aca` |
| `10x14x17` | 1494 | `certificates/global_49/10x14x17_m1494_Z.json.gz` | `6b25bccca76321f6097241dac8daedb3207405628e7564869573083548992eed` | `9f4f0726ee2e469d14d1b479f502ce56279bad1e91ffc0245b06a0936d583f9d` | `b1e0eaac56c3aba0e1af75bf4e5f4d5829a152291d25f42f9cef3a29339279b0` |
| `10x14x23` | 1976 | `certificates/global_49/10x14x23_m1976_Z.json.gz` | `8f29bd56a998dfc5902fe94ab0c9e0c94192f7a4334af998486f85109bc30023` | `5ab14bb94dae93892302a7fe7ef7e98b57ae5dc18affc23578dcca7b2f6dd797` | `932700531a060aca03684c138e268df371375af726cb9d2bedee5e44b76e79df` |
| `10x14x26` | 2197 | `certificates/global_49/10x14x26_m2197_Z.json.gz` | `85b5d70dca6a63a7596f35524f581998eef8b881b93948f9a3f752819239d674` | `53bc75c5e8bc30fdf93eead8718ed80ec952e4818dddc88fd740d22e19276fbf` | `9130e3cec7656b06c843aeda9c191939415447ec47e49dc01371022859835af8` |
| `14x28x32` | 6896 | `certificates/global_49/14x28x32_m6896_Z.json.gz` | `47cb5a6a7a2f38640b6944d477900a5ab8ff3417ac8279be1068dad0d9b9ff1b` | `354bf935894da96289d68172ec3c747cdfea88fceb14a8d44115970cedd15be8` | `640a43fd0f1dead443103fe8c525399eacd6a5496b18b66b681e790ff97014b8` |
| `21x21x32` | 7416 | `certificates/global_49/21x21x32_m7416_Z.json.gz` | `a82cc11dac59f1e7273d012a83770e7c5eddb781698d65a352215c621ce026c3` | `21df81f5e721eb4c867dfdc4982460fc812b9615ba9530ad75e2653ade64551e` | `3a00131c34eef991b00299062ffe0a61ef2fa0e7460d3a54556fb16331fd1aa6` |
| `6x15x15` | 867 | `certificates/ternary_2/6x15x15_m867_ZT.json` | `43f8346f22e15577ca46a1132b353f86482d366c6f25ab470b248aea018501c3` | `43f8346f22e15577ca46a1132b353f86482d366c6f25ab470b248aea018501c3` | `6680cbc0bddddaed39eb40fe43fadcc29f83e25dd3c96f231e1ecb7bc3bfa2ae` |
| `3x14x15` | 462 | `certificates/ternary_2/3x14x15_m462_ZT.json` | `66073c58a7ed3b55b95fcc84e8f9bb2d917ae6c64fb41d3b76dc3e6c95fd6ff5` | `66073c58a7ed3b55b95fcc84e8f9bb2d917ae6c64fb41d3b76dc3e6c95fd6ff5` | `1a6a497c6c81d81c4a884f2ee57359d21980f276b7f89df0b2426b74434e70e5` |

</details>

## 4. Reproduction and `ImportContributedSchemes` Pipeline

The upstream `v1.0.1` JSON files store `format`, `rank`, `convention` (`"trace"` or `"direct"`), and uppercase dense `U`, `V`, `W` arrays. Three files (`5x7x14`, `14x28x32`, `21x21x32`) use `convention: "direct"` (row-major `C`) and the remaining 48 use `convention: "trace"` (column-major `C^T`, identical to Perminov and `SchemeIO`). The helper script `tools/import_lyle_2026_fmm49.py` verifies every SHA-256 against `v1.0.1`, converts all 51 files to `SchemeIO` sparse format (`u_sparse`/`v_sparse`/`w_sparse`, col-major `w`), and checks every `SchemeIO.contentHash`:

```bash
# 1. Clone immutable release v1.0.1 and convert all 51 schemes to SchemeIO JSON
git clone --depth 1 --branch v1.0.1 https://github.com/waydelyle/fmm-49-tensor-records-and-obstructions.git /tmp/fmm49
python3 tools/import_lyle_2026_fmm49.py --source-dir /tmp/fmm49 --out-dir /tmp/fmm49_mmc

# 2. Gate dry-run, then import via ImportContributedSchemes
mvn -q -ntp exec:java -Dexec.mainClass=eu.solven.matmul.docs.migrate.ImportContributedSchemes \
    -Dexec.args="/tmp/fmm49_mmc --meta=references/contributions/lyle-2026-fmm-49.meta.json --field=Q"
```

## 5. Independent Exact Verification Receipts

- **Independent C++20 verifier on converted `SchemeIO` sparse files:** `51 / 51` passed across all `499,664,263` scalar Brent equations (`0` mismatches, `0` dead products, exact denominator-derived `fields[]` and `zt` verified on every file).
- **Upstream zero-float C++20 verifier (`verification/verify_tensors.cpp` in `v1.0.1`):** `51 / 51` passed (`49 / 49` global = `497,444,863` eqs; `2 / 2` `ZT` = `2,219,400` eqs; `0` mismatches; `7 / 7` negative controls passed).

