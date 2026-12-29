#!/usr/bin/env python3
"""Convert Wayde Lyle's v1.0.1 FMM-49 + 2-ZT dataset into MatMulCatalog SchemeIO JSON.

Reads the 51 verified non-commutative matrix multiplication tensor certificates from
https://github.com/waydelyle/fmm-49-tensor-records-and-obstructions (release v1.0.1,
commit 13dc82f37386299fbb5157e73528dca8877eb3e3, Zenodo DOI 10.5281/zenodo.25771784, MIT License), verifies every file against its
pinned SHA-256 checksum, converts to MatMulCatalog SchemeIO sparse JSON (n, m, u_sparse,
v_sparse, w_sparse with col-major W, exact rational strings, and coefficient-derived
fields[] / fields_not[] / zt), and verifies the exact SchemeIO content hash.

Zero third-party dependencies (Python 3 stdlib only).

Usage:
  python3 tools/import_lyle_2026_fmm49.py --source-dir /path/to/fmm49 --out-dir /tmp/fmm49_mmc
  python3 tools/import_lyle_2026_fmm49.py --fetch --out-dir /tmp/fmm49_mmc
  python3 tools/import_lyle_2026_fmm49.py --source-dir /path/to/fmm49 --out-dir /tmp/fmm49_mmc --verify-small
"""

from __future__ import annotations

import argparse
from fractions import Fraction
import gzip
import hashlib
import json
from math import gcd
from pathlib import Path
import urllib.request

UPSTREAM_REPO = "waydelyle/fmm-49-tensor-records-and-obstructions"
UPSTREAM_COMMIT = "13dc82f37386299fbb5157e73528dca8877eb3e3"
RAW_BASE = f"https://raw.githubusercontent.com/{UPSTREAM_REPO}/{UPSTREAM_COMMIT}"

MANIFEST = [
    {
        "kind": "global",
        "format": "4x11x13",
        "dims": [
            4,
            11,
            13
        ],
        "rank": 395,
        "ring": "Z[1/2]",
        "src_path": "certificates/global_49/4x11x13_m395_Z12.json.gz",
        "sha256_raw": "a8cd1f7bc1bc08f1b41f08dc13d0c78b565de2ad03e3a7e0df41bfff7f4599c9",
        "sha256_json": "7114fb82be7d91e45b5afc1220394f9a0ec724a108c09763f3b8b29a197e674d",
        "content_hash": "aa273f16bf3a0abeb55f182d0c7bc3aa7af4a0f46775886e86732604af77e425",
        "canonical_name": "4x11x13-r395-lyle_2026-aa273f1.json"
    },
    {
        "kind": "global",
        "format": "4x12x17",
        "dims": [
            4,
            12,
            17
        ],
        "rank": 546,
        "ring": "Z[1/2]",
        "src_path": "certificates/global_49/4x12x17_m546_Z12.json.gz",
        "sha256_raw": "123c2b32ec46ed72e388044d0b5c505b790ca9574fe1301e6e935287781e2f89",
        "sha256_json": "eed380adf6f55e71a4418564750c933627ba31963dfa0388bebcf1841131a4d0",
        "content_hash": "d71b120f29a15dc6603d662169d2ebf055d8f1f6be292e360674b0008ede2797",
        "canonical_name": "4x12x17-r546-lyle_2026-d71b120.json"
    },
    {
        "kind": "global",
        "format": "4x12x18",
        "dims": [
            4,
            12,
            18
        ],
        "rank": 576,
        "ring": "Z[1/2]",
        "src_path": "certificates/global_49/4x12x18_m576_Z12.json.gz",
        "sha256_raw": "1a47e3d634785e46295d259f240fc1d5b2169f263953dc6c0f47dfd37bc16fb0",
        "sha256_json": "98be320b634de48e154839c6c6104f8d52892dabd0181ebd36275c5effc4a97e",
        "content_hash": "c3793606143e5602a4f70b6d5af42dd14d8b178f0d0bfbfce7c8acd684816ae1",
        "canonical_name": "4x12x18-r576-lyle_2026-c379360.json"
    },
    {
        "kind": "global",
        "format": "4x12x31",
        "dims": [
            4,
            12,
            31
        ],
        "rank": 980,
        "ring": "Z",
        "src_path": "certificates/global_49/4x12x31_m980_Z.json.gz",
        "sha256_raw": "10a6ca7e11f42ade9cd9de6d29c81ec22f3dc8b677c8b4151d02e9ee9aaba95e",
        "sha256_json": "25f6be3da615a266dacb42b9a485296cc142b1bca380657607a33d4967ccecee",
        "content_hash": "e6f8a89af0f1847489b367b9ac3e61014ff0fe17fd7800edc407aa0de4c42414",
        "canonical_name": "4x12x31-r980-lyle_2026-e6f8a89.json"
    },
    {
        "kind": "global",
        "format": "5x7x14",
        "dims": [
            5,
            7,
            14
        ],
        "rank": 346,
        "ring": "ZT",
        "src_path": "certificates/global_49/5x7x14_m346_ZT.json.gz",
        "sha256_raw": "0cce703c247400e9964e78a4ba030e9bedde712379caf06fde8deecedb692008",
        "sha256_json": "16d7001650a49ac4b1f6b2a6f955eaa7560a7badef9736ed4cfb1f468ca2cd00",
        "content_hash": "2a9a2d92d45ce5da7e21b246a9b3afadd430b3d9c3f0cdd66ac992660152a397",
        "canonical_name": "5x7x14-r346-lyle_2026-2a9a2d9.json"
    },
    {
        "kind": "global",
        "format": "5x9x21",
        "dims": [
            5,
            9,
            21
        ],
        "rank": 633,
        "ring": "Z[1/2]",
        "src_path": "certificates/global_49/5x9x21_m633_Z12.json.gz",
        "sha256_raw": "e287d8420a4b09335c9f89ae38d970dcd725d8ad520d584fce3ce6076a021307",
        "sha256_json": "7036b0f0d7c18c81b310e5099abf5c454a6337ce4efd2a20a6862269465e23b3",
        "content_hash": "230b3adbee70574c68077ee1a94b6d04bac17587c7eff29e818a3fa00c57ee19",
        "canonical_name": "5x9x21-r633-lyle_2026-230b3ad.json"
    },
    {
        "kind": "global",
        "format": "5x9x22",
        "dims": [
            5,
            9,
            22
        ],
        "rank": 662,
        "ring": "Z[1/2]",
        "src_path": "certificates/global_49/5x9x22_m662_Z12.json.gz",
        "sha256_raw": "fd129d49ae96e245f4805c0b4c5d745f6061870fbba6f0d3eee18294e264facc",
        "sha256_json": "b346f564b547048444809d64b8fb80e7ae49e806c32845919d55be33d76a9ce9",
        "content_hash": "3cf6c04669d73625f0e250bcfa0a8ccdb133fe7f01679cfec329e01599424b7e",
        "canonical_name": "5x9x22-r662-lyle_2026-3cf6c04.json"
    },
    {
        "kind": "global",
        "format": "5x9x23",
        "dims": [
            5,
            9,
            23
        ],
        "rank": 690,
        "ring": "Z[1/2]",
        "src_path": "certificates/global_49/5x9x23_m690_Z12.json.gz",
        "sha256_raw": "d8dee13e7b19210532cd3d8af474b6f617f8e7658651486d28b121e7e6e59ec9",
        "sha256_json": "2f95df7070c64d64d07ab05d6c9a15dde09a0adc0ac94fafaf595a71ffc02d7a",
        "content_hash": "bd86e8e962310a5c427d0019ee8de2f8d12da839c017e2e569419ea8d6417f2d",
        "canonical_name": "5x9x23-r690-lyle_2026-bd86e8e.json"
    },
    {
        "kind": "global",
        "format": "5x10x17",
        "dims": [
            5,
            10,
            17
        ],
        "rank": 581,
        "ring": "Z[1/2]",
        "src_path": "certificates/global_49/5x10x17_m581_Z12.json.gz",
        "sha256_raw": "d1fbed5b54aeeb4eaace82282d48ecda52ab191200d90ba4fbfd74e00c67f7dc",
        "sha256_json": "d232ec4f946ac5a96b59853806d1622ae20393f6bca001291b03c285f68ecf1c",
        "content_hash": "ec07a9e90309be040beaaee6a86e09e824219c7bc4d1a1a787a1c455aa628b1c",
        "canonical_name": "5x10x17-r581-lyle_2026-ec07a9e.json"
    },
    {
        "kind": "global",
        "format": "5x11x17",
        "dims": [
            5,
            11,
            17
        ],
        "rank": 636,
        "ring": "Z[1/2]",
        "src_path": "certificates/global_49/5x11x17_m636_Z12.json.gz",
        "sha256_raw": "e7f23d76f187076b1574730679a52ec695c1fd61dc0c3e7bb508ac0607704020",
        "sha256_json": "3da020469d039328447105fb5db907f5fbb3063c0002324ffc61401311a44e64",
        "content_hash": "a3d656fda2a4d5aa37b94184afd02c09fd1e9f54ed4dedc2353451858b157213",
        "canonical_name": "5x11x17-r636-lyle_2026-a3d656f.json"
    },
    {
        "kind": "global",
        "format": "5x13x15",
        "dims": [
            5,
            13,
            15
        ],
        "rank": 667,
        "ring": "Z[1/2]",
        "src_path": "certificates/global_49/5x13x15_m667_Z12.json.gz",
        "sha256_raw": "21a3238998bc0bd32223f44035b5cc4bcb23add1a5d84d70696b03112a13edc3",
        "sha256_json": "39a328f9f3472c4a3fa88c723f800ccc732145926f0f87f026ab55d66a4da132",
        "content_hash": "1db08b704a29fca8559562c39f96c2b824cf726245e95c007b1d58e4e9e4cff2",
        "canonical_name": "5x13x15-r667-lyle_2026-1db08b7.json"
    },
    {
        "kind": "global",
        "format": "5x13x17",
        "dims": [
            5,
            13,
            17
        ],
        "rank": 750,
        "ring": "Z[1/2]",
        "src_path": "certificates/global_49/5x13x17_m750_Z12.json.gz",
        "sha256_raw": "47daaf765828bdbe0e1972e42677747e3206ad502117e660dd839f13611f7958",
        "sha256_json": "e79a5ce7b58989a4ed0a66b458c77a2882d28f2d4cd198c28dab973ee566e451",
        "content_hash": "2d5aef2d322e1a957e0fdc1dab0b1f7df59d6600dd4729f765d0d02efe8746f3",
        "canonical_name": "5x13x17-r750-lyle_2026-2d5aef2.json"
    },
    {
        "kind": "global",
        "format": "5x13x27",
        "dims": [
            5,
            13,
            27
        ],
        "rank": 1165,
        "ring": "Q",
        "src_path": "certificates/global_49/5x13x27_m1165_Q.json.gz",
        "sha256_raw": "52d2c276e72231ee1101bc2bbda60def6fe8286618e77a122cd0ded71a746e5c",
        "sha256_json": "ffacde7838bf2c983975c281c466a667d64693ce34fc2f942551346459634b04",
        "content_hash": "7cbf252d90fd858ed98c9dc6247078cb5f66275a51bb0dd2022f333aac3c8271",
        "canonical_name": "5x13x27-r1165-lyle_2026-7cbf252.json"
    },
    {
        "kind": "global",
        "format": "5x14x20",
        "dims": [
            5,
            14,
            20
        ],
        "rank": 932,
        "ring": "Z[1/2]",
        "src_path": "certificates/global_49/5x14x20_m932_Z12.json.gz",
        "sha256_raw": "a0876edc093d468bcd19e656450816b6d7920dc68b66ca9299097ca46cb313b1",
        "sha256_json": "8d9bd83d1158828ec29ad4a4e6b4f86442de14062f35ee69b92c3a92eed40f16",
        "content_hash": "fe5a83e7b103a470a0cacb643500d98301fd26384d74f9090320306bfdf4cef4",
        "canonical_name": "5x14x20-r932-lyle_2026-fe5a83e.json"
    },
    {
        "kind": "global",
        "format": "5x14x27",
        "dims": [
            5,
            14,
            27
        ],
        "rank": 1243,
        "ring": "Q",
        "src_path": "certificates/global_49/5x14x27_m1243_Q.json.gz",
        "sha256_raw": "5b26f59c5e4af116092f2d5040fe3cda3d169a7c1c88c2b7082f3b47c5428d7d",
        "sha256_json": "8c440dd0c5e68726cfe564e768175c9914006accd283acc9487394c401e79666",
        "content_hash": "76b7e7fea32168ebbc062a9dfd92f2a65b0944b9f6ce74c6a91c48a55cd9e705",
        "canonical_name": "5x14x27-r1243-lyle_2026-76b7e7f.json"
    },
    {
        "kind": "global",
        "format": "5x15x29",
        "dims": [
            5,
            15,
            29
        ],
        "rank": 1407,
        "ring": "Z[1/2]",
        "src_path": "certificates/global_49/5x15x29_m1407_Z12.json.gz",
        "sha256_raw": "967f0e47b83a134a0c14ad2655dcfeac2bb5faefd10cd37714272409ce7fac6b",
        "sha256_json": "0e3225d935adea7c6b8e9d88b25a0ac8e759448d760e2ceb2a7ae08f5d9fd88d",
        "content_hash": "73c0af4778145af282d2fd297ed6d5bfecdd20ca0a0bd1b8277d82874e0fb9b8",
        "canonical_name": "5x15x29-r1407-lyle_2026-73c0af4.json"
    },
    {
        "kind": "global",
        "format": "5x15x30",
        "dims": [
            5,
            15,
            30
        ],
        "rank": 1438,
        "ring": "Z[1/2]",
        "src_path": "certificates/global_49/5x15x30_m1438_Z12.json.gz",
        "sha256_raw": "304c7f6839e63a447c6a9e6e4a6d0c991d14a06c0441930d405682df3e1fb3bb",
        "sha256_json": "0164f3b2e71a8d5681b72a867d72978c9946c170a7a23053d748f8c809581837",
        "content_hash": "500bcb022296c76458e750d9529318eb00bc82454026d8772861938ced10fa7d",
        "canonical_name": "5x15x30-r1438-lyle_2026-500bcb0.json"
    },
    {
        "kind": "global",
        "format": "5x16x16",
        "dims": [
            5,
            16,
            16
        ],
        "rank": 863,
        "ring": "Q",
        "src_path": "certificates/global_49/5x16x16_m863_Q.json.gz",
        "sha256_raw": "19bc0000f1255017d3272fa4a08c1a61249643d0d8f81b00ed1152e348dae328",
        "sha256_json": "ebacc35a9ec4a710efd8d80e885764abdc06c8207b290983c4e78d244f74ee1f",
        "content_hash": "d08d2441480972b8537423297ecc3e96c3f77b1e1b752199416175616ec2ba5d",
        "canonical_name": "5x16x16-r863-lyle_2026-d08d244.json"
    },
    {
        "kind": "global",
        "format": "5x20x32",
        "dims": [
            5,
            20,
            32
        ],
        "rank": 2052,
        "ring": "Q",
        "src_path": "certificates/global_49/5x20x32_m2052_Q.json.gz",
        "sha256_raw": "9a1d91a861d24de7e425193d8ffcb4dff4900095b649a6bad37eb07ab161f59c",
        "sha256_json": "7aedaf6c2b15525e374f44f1c52aae011bb936fde4bbdcbb4d54f6fe599094ba",
        "content_hash": "d1a0ce226ca7be62f36960b317bcad484d5c6280215a038b9b3f6d8d18b66e34",
        "canonical_name": "5x20x32-r2052-lyle_2026-d1a0ce2.json"
    },
    {
        "kind": "global",
        "format": "5x21x24",
        "dims": [
            5,
            21,
            24
        ],
        "rank": 1609,
        "ring": "Q",
        "src_path": "certificates/global_49/5x21x24_m1609_Q.json.gz",
        "sha256_raw": "677d4cbe313f1fd8f8ad418d75939e16d63ed2d7d38c02f4866a894336970045",
        "sha256_json": "88894a06db115dfca2bb459a2b1e4dfb09928eaaeac759e1f8508c87fe667b75",
        "content_hash": "f25f77c944c98124e65af60ecd8d754d5471cffa918581cac5ce35aa55b16d66",
        "canonical_name": "5x21x24-r1609-lyle_2026-f25f77c.json"
    },
    {
        "kind": "global",
        "format": "6x8x17",
        "dims": [
            6,
            8,
            17
        ],
        "rank": 536,
        "ring": "Q",
        "src_path": "certificates/global_49/6x8x17_m536_Q.json.gz",
        "sha256_raw": "f16c3b645647b0451ec157321a88f63be97c1f7a15f466a5a4f3133b046035fb",
        "sha256_json": "55675486424160fb8f054e39fc402420555be9a53829ebdf90e5515ce341f22f",
        "content_hash": "3c67ff29c8db0c9a9754dc17edbf8fd5f99e89e5b22245208d377dd424de95a3",
        "canonical_name": "6x8x17-r536-lyle_2026-3c67ff2.json"
    },
    {
        "kind": "global",
        "format": "6x8x21",
        "dims": [
            6,
            8,
            21
        ],
        "rank": 655,
        "ring": "Z[1/2]",
        "src_path": "certificates/global_49/6x8x21_m655_Z12.json.gz",
        "sha256_raw": "d1bb9e0d460a0daf33b5a39861f2ad551186b2631933ede4c773663dc6fdfff1",
        "sha256_json": "9cbaa9196cfa3b83f8390c7e0ce21ece6a929bac28430d76aa19a9edefff31d7",
        "content_hash": "05533456400fd1268cbb551123ccc4ba2d73c4a421c2c4e1bc522ddbbc0658c5",
        "canonical_name": "6x8x21-r655-lyle_2026-0553345.json"
    },
    {
        "kind": "global",
        "format": "6x9x23",
        "dims": [
            6,
            9,
            23
        ],
        "rank": 772,
        "ring": "Z[1/2]",
        "src_path": "certificates/global_49/6x9x23_m772_Z12.json.gz",
        "sha256_raw": "87e42ef3eff1d2ba687ede0f735115a015a4f5ed561e581abfa306d47e89ad55",
        "sha256_json": "6ec86c2fc76b5f4ba81a83d9d2ce7d76adb286046962958d29ad83ba4d9da851",
        "content_hash": "8d1f4cda0ebd046eb3a4cc09c71c3f650fad4124c8b087a9a60c5ab3a0f252c4",
        "canonical_name": "6x9x23-r772-lyle_2026-8d1f4cd.json"
    },
    {
        "kind": "global",
        "format": "6x11x22",
        "dims": [
            6,
            11,
            22
        ],
        "rank": 912,
        "ring": "Z[1/2]",
        "src_path": "certificates/global_49/6x11x22_m912_Z12.json.gz",
        "sha256_raw": "b80f05be36dbcdadf6a00e10fb2bb87cb8844f334b6c0af2bf22a790abd77ab6",
        "sha256_json": "0bb2ce1e355dec0397ac28eb4f1c7e9321cdeff08602c7ae58b6e1eb370b365a",
        "content_hash": "9e01e52baa8c3cf857ac8cdf560e4b2e687eeff818405d6f76cc9c637d096ee4",
        "canonical_name": "6x11x22-r912-lyle_2026-9e01e52.json"
    },
    {
        "kind": "global",
        "format": "7x9x13",
        "dims": [
            7,
            9,
            13
        ],
        "rank": 559,
        "ring": "ZT",
        "src_path": "certificates/global_49/7x9x13_m559_ZT.json.gz",
        "sha256_raw": "5b24db65367903883a2380961057248908fcf95d3f11740b8d83d1fca3f845d0",
        "sha256_json": "9dbd24dae322fab18ba7207a4a01a6c8d7bb6824ea2c519ec1302886427a0a57",
        "content_hash": "16d565622a78f7dd3f5c73a3ae59a32768920f08783904759268b441fb21ae3a",
        "canonical_name": "7x9x13-r559-lyle_2026-16d5656.json"
    },
    {
        "kind": "global",
        "format": "7x9x20",
        "dims": [
            7,
            9,
            20
        ],
        "rank": 812,
        "ring": "Q",
        "src_path": "certificates/global_49/7x9x20_m812_Q.json.gz",
        "sha256_raw": "8e76585635fbc44b46b49ee6566869c702fe9a677fa513f0fbafc1ccf2fc738a",
        "sha256_json": "cd4a66531ded74a24f7d5377828ac6eddeacd96166bb68128ca69dcb94bd45c9",
        "content_hash": "e93c671490b04fe3719c91613078cf38319fd3973b85b33785a2b286a9d39045",
        "canonical_name": "7x9x20-r812-lyle_2026-e93c671.json"
    },
    {
        "kind": "global",
        "format": "7x9x21",
        "dims": [
            7,
            9,
            21
        ],
        "rank": 847,
        "ring": "Q",
        "src_path": "certificates/global_49/7x9x21_m847_Q.json.gz",
        "sha256_raw": "019ab50778bc4405d4ffaa6004caa77f6e958b34e19b19567b31f5f8d61e6295",
        "sha256_json": "f23e21f797b1bcf61d37571b46d230c4240994da7ace6d570a7c4fbd92d779e0",
        "content_hash": "b1cbc00cba4df7347c959762ce8240aae1ee419715317a47015ab1e43cfb30a1",
        "canonical_name": "7x9x21-r847-lyle_2026-b1cbc00.json"
    },
    {
        "kind": "global",
        "format": "7x9x22",
        "dims": [
            7,
            9,
            22
        ],
        "rank": 890,
        "ring": "Q",
        "src_path": "certificates/global_49/7x9x22_m890_Q.json.gz",
        "sha256_raw": "6829109c3bb503a185304c33236b921cf372be0e046cc7b09048b9e2f97576fb",
        "sha256_json": "94749e5a6e756d1f565d3e1d2ccde2ba20269f2cadba18f2cc1012c85ca977bc",
        "content_hash": "4e1fba57abeba223f62768e838d89a41b68e785788bb38dd21b8c48fea11076c",
        "canonical_name": "7x9x22-r890-lyle_2026-4e1fba5.json"
    },
    {
        "kind": "global",
        "format": "7x9x23",
        "dims": [
            7,
            9,
            23
        ],
        "rank": 931,
        "ring": "Z[1/2]",
        "src_path": "certificates/global_49/7x9x23_m931_Z12.json.gz",
        "sha256_raw": "b1e4f8e699ae3740da30a69cb57a950179918ae35b1461ead1461e7020654f93",
        "sha256_json": "ee0b0ee7df104ba2e73878884cca6c7c3f457c4cc3426173bda988ddd78a4ad8",
        "content_hash": "2c7d974bb41c802b0c5b3aff09316f2925dada7368df33f9c8ae07a868aa90e6",
        "canonical_name": "7x9x23-r931-lyle_2026-2c7d974.json"
    },
    {
        "kind": "global",
        "format": "7x11x17",
        "dims": [
            7,
            11,
            17
        ],
        "rank": 861,
        "ring": "Z[1/2]",
        "src_path": "certificates/global_49/7x11x17_m861_Z12.json.gz",
        "sha256_raw": "ff000c9533021e26406bd39f42d68f45fe0401299a558e6b5c6fcd4457a10f0e",
        "sha256_json": "ea172c9753365a728da5d8239d85def52b95bb83404a5c1b42f28f05668107f6",
        "content_hash": "7a328ec7fa6654a943736e6aaa149a0e8ce7987114a7c64ee043f6fc99dffffe",
        "canonical_name": "7x11x17-r861-lyle_2026-7a328ec.json"
    },
    {
        "kind": "global",
        "format": "7x12x16",
        "dims": [
            7,
            12,
            16
        ],
        "rank": 870,
        "ring": "Q",
        "src_path": "certificates/global_49/7x12x16_m870_Q.json.gz",
        "sha256_raw": "43aa268ab7c928efee4a2cb25309046aa804e7b69a1d8c505d8a7c4556367f38",
        "sha256_json": "de23e6b594d316b63addbc75724440e723f5c1f42b162c5c0069854176bce988",
        "content_hash": "3003423905dd63c216c40b4861558f988e6f29fbae75faf5cbeb0fddb2cbc78b",
        "canonical_name": "7x12x16-r870-lyle_2026-3003423.json"
    },
    {
        "kind": "global",
        "format": "7x12x17",
        "dims": [
            7,
            12,
            17
        ],
        "rank": 930,
        "ring": "Z[1/2]",
        "src_path": "certificates/global_49/7x12x17_m930_Z12.json.gz",
        "sha256_raw": "3e35178cf9056ae4b689f4872d1f6c0ba7a16842f9135f49687bd76ed8cb647c",
        "sha256_json": "1460180f0f0d46c852ca1c43a706c34d04cb3afcb30512754153a3f478a5b38b",
        "content_hash": "947a88dd04428443c988c89d27a41130a9ae71b3cbe4933d6a37cf9cb13d285d",
        "canonical_name": "7x12x17-r930-lyle_2026-947a88d.json"
    },
    {
        "kind": "global",
        "format": "7x13x17",
        "dims": [
            7,
            13,
            17
        ],
        "rank": 1014,
        "ring": "Z[1/2]",
        "src_path": "certificates/global_49/7x13x17_m1014_Z12.json.gz",
        "sha256_raw": "54ace9a4b72b6dc27a61f7232aa7feea3f827ec40c79877b609ffb0c630dca4a",
        "sha256_json": "a0d9559a286ebedbb172da84348bb39017f79b1bb7599a3e499ea3c85d2da8f8",
        "content_hash": "a8a10bb44d60227d8bec55ce7e7dbf1c618a16d0d0cf97b6118cc25c5f8a3256",
        "canonical_name": "7x13x17-r1014-lyle_2026-a8a10bb.json"
    },
    {
        "kind": "global",
        "format": "7x13x18",
        "dims": [
            7,
            13,
            18
        ],
        "rank": 1057,
        "ring": "Z[1/2]",
        "src_path": "certificates/global_49/7x13x18_m1057_Z12.json.gz",
        "sha256_raw": "87d0a59aa6e14a8cfb1a2a7ca3fafbe1ab2e5159d043515d11c168d885294af3",
        "sha256_json": "f74edebe9e13ed0685519a65386d2e2b7c32f05ce777adb172c0d637c071ca8f",
        "content_hash": "0df0cd097005b219d1a4154100726d706d943f0eca6db3e8bddc2dcb14375ea4",
        "canonical_name": "7x13x18-r1057-lyle_2026-0df0cd0.json"
    },
    {
        "kind": "global",
        "format": "7x13x27",
        "dims": [
            7,
            13,
            27
        ],
        "rank": 1550,
        "ring": "Q",
        "src_path": "certificates/global_49/7x13x27_m1550_Q.json.gz",
        "sha256_raw": "e8dcdd3a84a21a90e8c21b192eb40e9e54e3c271986f6fc688d9f54d9b3999bc",
        "sha256_json": "d5fd9b347c0f3dc86b788033d47a9654088e275f4d0d97fbe48585cb2d94aad1",
        "content_hash": "f946e57578be73748dec9e9817bda8f36b401d88587b4e02f37dbe02a91d26e8",
        "canonical_name": "7x13x27-r1550-lyle_2026-f946e57.json"
    },
    {
        "kind": "global",
        "format": "8x10x26",
        "dims": [
            8,
            10,
            26
        ],
        "rank": 1294,
        "ring": "Q",
        "src_path": "certificates/global_49/8x10x26_m1294_Q.json.gz",
        "sha256_raw": "f2ce865f2e3ecd8cb3f4ddd74d3eee46aa0957916208d3f1dd030a1610edeee9",
        "sha256_json": "d0ff45c67cff53bd4a5d58d989a941b5b7bcf51970bafc6e1fe7a9dde3422b40",
        "content_hash": "f34d2f2184433da37227919638f0d73e45c6871c41dd50b60f30b1d16fee6220",
        "canonical_name": "8x10x26-r1294-lyle_2026-f34d2f2.json"
    },
    {
        "kind": "global",
        "format": "8x10x27",
        "dims": [
            8,
            10,
            27
        ],
        "rank": 1332,
        "ring": "Q",
        "src_path": "certificates/global_49/8x10x27_m1332_Q.json.gz",
        "sha256_raw": "240ec00f19567849c58a347a9d8b66f855a289cd2c169042ed71c63434613776",
        "sha256_json": "47b25652abb9575fc17f86b361c61ba9a0b7d5318fbf03e30131f8dbb32e014a",
        "content_hash": "306e1838289cd933fb83795b8eac8cfde93ff5e4786c0d3785fd8796bfa4c253",
        "canonical_name": "8x10x27-r1332-lyle_2026-306e183.json"
    },
    {
        "kind": "global",
        "format": "8x10x29",
        "dims": [
            8,
            10,
            29
        ],
        "rank": 1446,
        "ring": "Q",
        "src_path": "certificates/global_49/8x10x29_m1446_Q.json.gz",
        "sha256_raw": "3183181576e048579f7d129e2d20d9d383b930b9168f12d7a769d1bf3531685e",
        "sha256_json": "81ac411a7949e5a6f9de2b019a02f64f4cee853313e2e51a654505b017629b8d",
        "content_hash": "33a33421c16bbe0665b334ea732b387b7dcd73181c55ac5ffac559740a3e90c5",
        "canonical_name": "8x10x29-r1446-lyle_2026-33a3342.json"
    },
    {
        "kind": "global",
        "format": "8x10x30",
        "dims": [
            8,
            10,
            30
        ],
        "rank": 1488,
        "ring": "Q",
        "src_path": "certificates/global_49/8x10x30_m1488_Q.json.gz",
        "sha256_raw": "b785401df972e2b27357c200d588c4cd0fd1e487344448dcd6fb62eb64f0b089",
        "sha256_json": "42fac871b16822e3559174887483e6460485f624b173ea4aa2891e6b9ccecae9",
        "content_hash": "033c30b9bef60c42a88c240ec994fd3897be6abc031a29ce9957c4c56225bfeb",
        "canonical_name": "8x10x30-r1488-lyle_2026-033c30b.json"
    },
    {
        "kind": "global",
        "format": "8x11x14",
        "dims": [
            8,
            11,
            14
        ],
        "rank": 796,
        "ring": "Z[1/2]",
        "src_path": "certificates/global_49/8x11x14_m796_Z12.json.gz",
        "sha256_raw": "c7f490dfdb942515f573e060a9036bb690febb67bfe9d23072312a6b563958b8",
        "sha256_json": "a13eeba5502dd01aedcc049f6969ce582a026b1e857dd4fe167e44c89c090a54",
        "content_hash": "0d7e8f14a71491fc91f62c1c99c5246e91ac9cf39fb78e40f17695324fd0c49e",
        "canonical_name": "8x11x14-r796-lyle_2026-0d7e8f1.json"
    },
    {
        "kind": "global",
        "format": "8x14x17",
        "dims": [
            8,
            14,
            17
        ],
        "rank": 1200,
        "ring": "Z[1/2]",
        "src_path": "certificates/global_49/8x14x17_m1200_Z12.json.gz",
        "sha256_raw": "a65af35e3f87e02968ea025560f5b5c12a34fe1c38923717cd5eb4dc39a00f65",
        "sha256_json": "40bc628c7f3b7a670220cd5c567ed5fe47b4564c057cb6109030a35b8bf64f9b",
        "content_hash": "d680d39b5ebe2e786442d663c2a4165523776939632507c966943df0a7d065f8",
        "canonical_name": "8x14x17-r1200-lyle_2026-d680d39.json"
    },
    {
        "kind": "global",
        "format": "9x11x13",
        "dims": [
            9,
            11,
            13
        ],
        "rank": 830,
        "ring": "Z[1/2]",
        "src_path": "certificates/global_49/9x11x13_m830_Z12.json.gz",
        "sha256_raw": "7459c48cbae1d4f8a3e738deffc15bcd5bfc741011b9f6026c2178b0300ca07d",
        "sha256_json": "6171faf80a7d104975c411646089cb91d54385ca275ad06a767bdfb6f45cd1af",
        "content_hash": "73b2edc3edab25b9bd126508db9dabe80953840643509cdf8468766b58d71c44",
        "canonical_name": "9x11x13-r830-lyle_2026-73b2edc.json"
    },
    {
        "kind": "global",
        "format": "9x13x13",
        "dims": [
            9,
            13,
            13
        ],
        "rank": 972,
        "ring": "Z[1/2]",
        "src_path": "certificates/global_49/9x13x13_m972_Z12.json.gz",
        "sha256_raw": "65b3a1a65814a3594b0d0ad9ca46fc1e4dfea33da12415fc290c1a0607fcd34f",
        "sha256_json": "a7143b4fc7074e19032f53f5c7cdc240013cf569e4d49b28c4585fb14ced0218",
        "content_hash": "3f8aadff2e4185dbffc6da88d7d84bf8fd9d2432310b4c4f5431d0e13cbf9673",
        "canonical_name": "9x13x13-r972-lyle_2026-3f8aadf.json"
    },
    {
        "kind": "global",
        "format": "10x11x20",
        "dims": [
            10,
            11,
            20
        ],
        "rank": 1380,
        "ring": "Z",
        "src_path": "certificates/global_49/10x11x20_m1380_Z.json.gz",
        "sha256_raw": "787560a51fcb82c80107896ec3661a346514154758c3217e1c8cbde0e2f848a5",
        "sha256_json": "5bad2dcd090643bf35dba3dd65fdfe927ccef84602cbdc1891ce8f634d718888",
        "content_hash": "e2a6fb20aa7d73bafd61c1007937930a0d06de80d488bac5bac376d5f1f33aca",
        "canonical_name": "10x11x20-r1380-lyle_2026-e2a6fb2.json"
    },
    {
        "kind": "global",
        "format": "10x14x17",
        "dims": [
            10,
            14,
            17
        ],
        "rank": 1494,
        "ring": "Z",
        "src_path": "certificates/global_49/10x14x17_m1494_Z.json.gz",
        "sha256_raw": "6b25bccca76321f6097241dac8daedb3207405628e7564869573083548992eed",
        "sha256_json": "9f4f0726ee2e469d14d1b479f502ce56279bad1e91ffc0245b06a0936d583f9d",
        "content_hash": "b1e0eaac56c3aba0e1af75bf4e5f4d5829a152291d25f42f9cef3a29339279b0",
        "canonical_name": "10x14x17-r1494-lyle_2026-b1e0eaa.json"
    },
    {
        "kind": "global",
        "format": "10x14x23",
        "dims": [
            10,
            14,
            23
        ],
        "rank": 1976,
        "ring": "Z",
        "src_path": "certificates/global_49/10x14x23_m1976_Z.json.gz",
        "sha256_raw": "8f29bd56a998dfc5902fe94ab0c9e0c94192f7a4334af998486f85109bc30023",
        "sha256_json": "5ab14bb94dae93892302a7fe7ef7e98b57ae5dc18affc23578dcca7b2f6dd797",
        "content_hash": "932700531a060aca03684c138e268df371375af726cb9d2bedee5e44b76e79df",
        "canonical_name": "10x14x23-r1976-lyle_2026-9327005.json"
    },
    {
        "kind": "global",
        "format": "10x14x26",
        "dims": [
            10,
            14,
            26
        ],
        "rank": 2197,
        "ring": "Z",
        "src_path": "certificates/global_49/10x14x26_m2197_Z.json.gz",
        "sha256_raw": "85b5d70dca6a63a7596f35524f581998eef8b881b93948f9a3f752819239d674",
        "sha256_json": "53bc75c5e8bc30fdf93eead8718ed80ec952e4818dddc88fd740d22e19276fbf",
        "content_hash": "9130e3cec7656b06c843aeda9c191939415447ec47e49dc01371022859835af8",
        "canonical_name": "10x14x26-r2197-lyle_2026-9130e3c.json"
    },
    {
        "kind": "global",
        "format": "14x28x32",
        "dims": [
            14,
            28,
            32
        ],
        "rank": 6896,
        "ring": "Z",
        "src_path": "certificates/global_49/14x28x32_m6896_Z.json.gz",
        "sha256_raw": "47cb5a6a7a2f38640b6944d477900a5ab8ff3417ac8279be1068dad0d9b9ff1b",
        "sha256_json": "354bf935894da96289d68172ec3c747cdfea88fceb14a8d44115970cedd15be8",
        "content_hash": "640a43fd0f1dead443103fe8c525399eacd6a5496b18b66b681e790ff97014b8",
        "canonical_name": "14x28x32-r6896-lyle_2026-640a43f.json"
    },
    {
        "kind": "global",
        "format": "21x21x32",
        "dims": [
            21,
            21,
            32
        ],
        "rank": 7416,
        "ring": "Z",
        "src_path": "certificates/global_49/21x21x32_m7416_Z.json.gz",
        "sha256_raw": "a82cc11dac59f1e7273d012a83770e7c5eddb781698d65a352215c621ce026c3",
        "sha256_json": "21df81f5e721eb4c867dfdc4982460fc812b9615ba9530ad75e2653ade64551e",
        "content_hash": "3a00131c34eef991b00299062ffe0a61ef2fa0e7460d3a54556fb16331fd1aa6",
        "canonical_name": "21x21x32-r7416-lyle_2026-3a00131.json"
    },
    {
        "kind": "ternary",
        "format": "6x15x15",
        "dims": [
            6,
            15,
            15
        ],
        "rank": 867,
        "ring": "ZT",
        "src_path": "certificates/ternary_2/6x15x15_m867_ZT.json",
        "sha256_raw": "43f8346f22e15577ca46a1132b353f86482d366c6f25ab470b248aea018501c3",
        "sha256_json": "43f8346f22e15577ca46a1132b353f86482d366c6f25ab470b248aea018501c3",
        "content_hash": "6680cbc0bddddaed39eb40fe43fadcc29f83e25dd3c96f231e1ecb7bc3bfa2ae",
        "canonical_name": "6x15x15-r867-lyle_2026-6680cbc.json"
    },
    {
        "kind": "ternary",
        "format": "3x14x15",
        "dims": [
            3,
            14,
            15
        ],
        "rank": 462,
        "ring": "ZT",
        "src_path": "certificates/ternary_2/3x14x15_m462_ZT.json",
        "sha256_raw": "66073c58a7ed3b55b95fcc84e8f9bb2d917ae6c64fb41d3b76dc3e6c95fd6ff5",
        "sha256_json": "66073c58a7ed3b55b95fcc84e8f9bb2d917ae6c64fb41d3b76dc3e6c95fd6ff5",
        "content_hash": "1a6a497c6c81d81c4a884f2ee57359d21980f276b7f89df0b2426b74434e70e5",
        "canonical_name": "3x14x15-r462-lyle_2026-1a6a497.json"
    }
]


def parse_rat(v) -> Fraction:
    if isinstance(v, int):
        return Fraction(v, 1)
    if isinstance(v, str):
        return Fraction(v.strip())
    raise ValueError(f"Unsupported coefficient token: {v!r}")


def format_token(q: Fraction):
    return int(q.numerator) if q.denominator == 1 else f"{q.numerator}/{q.denominator}"


def compute_schemeio_hash(n1: int, n2: int, n3: int, r: int, U, V, W_rm) -> str:
    all_int = True
    for mat in (U, V, W_rm):
        for row in mat:
            for q in row:
                if q.denominator != 1:
                    all_int = False
                    break
            if not all_int:
                break
        if not all_int:
            break
    exact = not all_int
    parts = [f"{n1}x{n2}x{n3}r{r};"]
    for tag, mat in (("U", U), ("V", V), ("W", W_rm)):
        for c in range(r):
            for pos, q in enumerate(mat[c]):
                if q == 0:
                    continue
                if exact:
                    tok = str(q.numerator) if q.denominator == 1 else f"{q.numerator}/{q.denominator}"
                else:
                    tok = str(q.numerator * 1_000_000)
                parts.append(f"{tag}{pos}:{c}:{tok};")
    return hashlib.sha256("".join(parts).encode("utf-8")).hexdigest()


def exact_brent_verify(n1: int, n2: int, n3: int, r: int, U, V, W_rm) -> int:
    def lcm(a: int, b: int) -> int:
        return a // gcd(a, b) * b

    mn, np_, mp = n1 * n2, n2 * n3, n1 * n3
    u_by_a = [[] for _ in range(mn)]
    v_nz = [[] for _ in range(r)]
    w_nz = [[] for _ in range(r)]
    D_r = [1] * r
    D = 1
    for k in range(r):
        du = dv = dw = 1
        for q in U[k]:
            if q != 0:
                du = lcm(du, q.denominator)
        for q in V[k]:
            if q != 0:
                dv = lcm(dv, q.denominator)
        for q in W_rm[k]:
            if q != 0:
                dw = lcm(dw, q.denominator)
        D_r[k] = du * dv * dw
        D = lcm(D, D_r[k])
        for pos, q in enumerate(U[k]):
            if q != 0:
                u_by_a[pos].append((k, q.numerator * (du // q.denominator)))
        for pos, q in enumerate(V[k]):
            if q != 0:
                v_nz[k].append((pos, q.numerator * (dv // q.denominator)))
        for pos, q in enumerate(W_rm[k]):
            if q != 0:
                w_nz[k].append((pos, q.numerator * (dw // q.denominator)))
    scale = [D // D_r[k] for k in range(r)]
    mismatches = 0
    for u_idx in range(mn):
        a, b = divmod(u_idx, n2)
        acc = {}
        for k, uval in u_by_a[u_idx]:
            su = uval * scale[k]
            for v_idx, vval in v_nz[k]:
                suv = su * vval
                for w_idx, wval in w_nz[k]:
                    key = (v_idx, w_idx)
                    acc[key] = acc.get(key, 0) + suv * wval
        targets = set()
        for col in range(n3):
            v_idx = b * n3 + col
            w_idx = a * n3 + col
            targets.add((v_idx, w_idx))
            if acc.get((v_idx, w_idx), 0) != D:
                mismatches += 1
        for key, val in acc.items():
            if key not in targets and val != 0:
                mismatches += 1
    return mismatches


def read_upstream_bytes(entry: dict, source_dir: Path | None, fetch: bool) -> bytes:
    rel = entry["src_path"]
    if source_dir is not None:
        raw = (source_dir / rel).read_bytes()
    elif fetch:
        url = f"{RAW_BASE}/{rel}"
        with urllib.request.urlopen(url, timeout=60) as resp:
            raw = resp.read()
    else:
        raise RuntimeError("Specify either --source-dir or --fetch")
    got = hashlib.sha256(raw).hexdigest()
    if got != entry["sha256_raw"]:
        raise RuntimeError(f"SHA-256 mismatch for {rel}: got {got}, expected {entry['sha256_raw']}")
    return raw


def convert_entry(entry: dict, raw: bytes, verify_brent: bool) -> tuple[str, dict]:
    json_bytes = gzip.decompress(raw) if entry["src_path"].endswith(".gz") else raw
    jsha = hashlib.sha256(json_bytes).hexdigest()
    if jsha != entry["sha256_json"]:
        raise RuntimeError(f"Decompressed SHA-256 mismatch for {entry['src_path']}")
    d = json.loads(json_bytes.decode("utf-8"))
    n1, n2, n3 = d["format"]
    r = d["rank"]
    conv = d["convention"]
    if [n1, n2, n3] != entry["dims"] or r != entry["rank"]:
        raise RuntimeError(f"Shape/rank mismatch for {entry['src_path']}")

    U = [[parse_rat(x) for x in row] for row in d["U"]]
    V = [[parse_rat(x) for x in row] for row in d["V"]]
    W_in = [[parse_rat(x) for x in row] for row in d["W"]]
    W_rm = []
    for row in W_in:
        if conv == "direct":
            W_rm.append(row)
        elif conv == "trace":
            w_row = [Fraction(0)] * (n1 * n3)
            for i in range(n1):
                for j in range(n3):
                    w_row[i * n3 + j] = row[j * n1 + i]
            W_rm.append(w_row)
        else:
            raise ValueError(f"Unknown convention: {conv}")

    all_int = True
    all_zt = True
    den2 = False
    den3 = False
    nnz_u = nnz_v = nnz_w = 0
    for idx_m, mat in enumerate((U, V, W_rm)):
        for row in mat:
            for q in row:
                if q == 0:
                    continue
                if idx_m == 0:
                    nnz_u += 1
                elif idx_m == 1:
                    nnz_v += 1
                else:
                    nnz_w += 1
                if q.denominator != 1:
                    all_int = False
                    all_zt = False
                    if q.denominator % 2 == 0:
                        den2 = True
                    if q.denominator % 3 == 0:
                        den3 = True
                elif abs(q.numerator) > 1:
                    all_zt = False

    chash = compute_schemeio_hash(n1, n2, n3, r, U, V, W_rm)
    if chash != entry["content_hash"]:
        raise RuntimeError(f"Content hash mismatch for {entry['format']}: got {chash}, expected {entry['content_hash']}")

    if verify_brent:
        mis = exact_brent_verify(n1, n2, n3, r, U, V, W_rm)
        if mis != 0:
            raise RuntimeError(f"Brent verification failed for {entry['format']}: {mis} mismatches")

    fields = []
    fields_not = []
    (fields if not den2 else fields_not).append("F2")
    (fields if not den3 else fields_not).append("F3")
    (fields if all_int else fields_not).append("Z")
    fields.extend(["Q", "R", "C"])

    def sparse_map(mat, is_w: bool) -> dict:
        out = {}
        for k in range(r):
            row = mat[k]
            idxs = []
            coefs = []
            if is_w:
                for i in range(n1):
                    for j in range(n3):
                        q = row[i * n3 + j]
                        if q != 0:
                            idxs.append(j * n1 + i)
                            coefs.append(format_token(q))
            else:
                for pos, q in enumerate(row):
                    if q != 0:
                        idxs.append(pos)
                        coefs.append(format_token(q))
            out[str(k)] = {"i": idxs, "c": coefs}
        return out

    flat_adds = (nnz_u - r) + (nnz_v - r) + (nnz_w - n1 * n3)
    obj = {
        "n": [n1, n2, n3],
        "m": r,
        "fields": fields,
        "fields_not": fields_not,
        "commutative": False,
        "zt": all_zt,
        "verified": True,
        "additions": flat_adds,
        "hash": chash,
        "source": "Lyle 2026",
        "year": 2026,
        "source_url": f"https://github.com/{UPSTREAM_REPO}/blob/{UPSTREAM_COMMIT}/{entry['src_path']}",
        "discovery": "TBD",
        "u_sparse": sparse_map(U, False),
        "v_sparse": sparse_map(V, False),
        "w_sparse": sparse_map(W_rm, True),
    }
    return entry["canonical_name"], obj


def main() -> None:
    ap = argparse.ArgumentParser(description="Convert Lyle 2026 v1.0.1 FMM-49 + 2-ZT certificates to SchemeIO JSON.")
    ap.add_argument("--source-dir", type=Path, default=None, help="Local clone of fmm-49-tensor-records-and-obstructions (v1.0.1)")
    ap.add_argument("--fetch", action="store_true", help="Fetch pinned files directly from GitHub raw URLs")
    ap.add_argument("--out-dir", type=Path, required=True, help="Output directory for SchemeIO JSON files")
    ap.add_argument("--max-dim", type=int, default=32, help="Only convert shapes with max(n,m,p) <= max-dim")
    ap.add_argument("--verify-small", action="store_true", help="Run exact Python Brent verification on shapes with max_dim <= 16")
    args = ap.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    count = 0
    for entry in MANIFEST:
        if max(entry["dims"]) > args.max_dim:
            continue
        raw = read_upstream_bytes(entry, args.source_dir, args.fetch)
        do_verify = args.verify_small and max(entry["dims"]) <= 16
        fname, obj = convert_entry(entry, raw, verify_brent=do_verify)
        (args.out_dir / fname).write_text(json.dumps(obj, separators=(",", ":")), encoding="utf-8")
        count += 1
        print(f"OK {fname} fields={obj['fields']} zt={obj['zt']} verified_py={do_verify}")
    print(f"Converted {count} scheme(s) into {args.out_dir}")


if __name__ == "__main__":
    main()
