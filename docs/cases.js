const measured = [
  {
    "id": "core-4",
    "name": [
      "Caffeine",
      "咖啡因"
    ],
    "basis": "def2-SVP",
    "xc": "PBE0",
    "backend": "df",
    "aos": 246,
    "level": 3,
    "repeat": 3,
    "cap": 384.0,
    "cache": 300.643488,
    "fallback": 0,
    "error": 2.1373125491663814e-11,
    "times": {
      "native": 41.53517450000072,
      "grid": 29.490242300002137,
      "delta": 20.720853999999235
    }
  },
  {
    "id": "large-1",
    "name": [
      "Estradiol",
      "雌二醇"
    ],
    "basis": "6-31G(d)",
    "xc": "PBE0",
    "backend": "df",
    "aos": 328,
    "level": 2,
    "repeat": 2,
    "cap": 1500.0,
    "cache": 840.015872,
    "fallback": 0,
    "error": 4.547473508864641e-12,
    "times": {
      "native": 85.39159400000062,
      "delta": 55.9814951499975
    }
  },
  {
    "id": "large-2",
    "name": [
      "Strychnine",
      "士的宁"
    ],
    "basis": "6-31G(d)",
    "xc": "PBE0",
    "backend": "df",
    "aos": 394,
    "level": 2,
    "repeat": 2,
    "cap": 1500.0,
    "cache": 1400.849664,
    "fallback": 0,
    "error": 1.8189894035458565e-12,
    "times": {
      "native": 158.15846885000065,
      "delta": 92.38882589999776
    }
  },
  {
    "id": "large-3",
    "name": [
      "Tetrodotoxin",
      "河豚毒素"
    ],
    "basis": "6-31G(d)",
    "xc": "PBE0",
    "backend": "df",
    "aos": 342,
    "level": 2,
    "repeat": 2,
    "cap": 1500.0,
    "cache": 903.429936,
    "fallback": 0,
    "error": 1.0913936421275139e-11,
    "times": {
      "native": 102.35421514999689,
      "delta": 60.044557450000866
    }
  },
  {
    "id": "core-3",
    "name": [
      "Aspirin",
      "阿司匹林"
    ],
    "basis": "cc-pVDZ",
    "xc": "PBE0",
    "backend": "df",
    "aos": 222,
    "level": 3,
    "repeat": 3,
    "cap": 384.0,
    "cache": 215.666784,
    "fallback": 0,
    "error": 1.864464138634503e-11,
    "times": {
      "native": 34.38692350000201,
      "grid": 22.015388100000564,
      "delta": 16.744817700004205
    }
  },
  {
    "id": "core-5",
    "name": [
      "Anthracene",
      "蒽"
    ],
    "basis": "def2-SVP",
    "xc": "B3LYP",
    "backend": "df",
    "aos": 246,
    "level": 3,
    "repeat": 3,
    "cap": 384.0,
    "cache": 297.73872,
    "fallback": 0,
    "error": 5.9117155615240335e-12,
    "times": {
      "native": 32.89838360000431,
      "grid": 24.85379390000162,
      "delta": 18.683197799997288
    }
  },
  {
    "id": "core-2",
    "name": [
      "Naphthalene",
      "萘"
    ],
    "basis": "6-31G(d)",
    "xc": "PBE0",
    "backend": "df",
    "aos": 156,
    "level": 3,
    "repeat": 3,
    "cap": 384.0,
    "cache": 86.052096,
    "fallback": 0,
    "error": 6.139089236967266e-12,
    "times": {
      "native": 12.360528400000476,
      "grid": 8.703090700000757,
      "delta": 7.4496085999999195
    }
  },
  {
    "id": "core-1",
    "name": [
      "Toluene",
      "甲苯"
    ],
    "basis": "def2-SVP",
    "xc": "PBE0",
    "backend": "df",
    "aos": 138,
    "level": 3,
    "repeat": 3,
    "cap": 384.0,
    "cache": 50.961744,
    "fallback": 0,
    "error": 2.2737367544323206e-12,
    "times": {
      "native": 8.764737800003786,
      "grid": 5.344225600005302,
      "delta": 4.605982699999004
    }
  },
  {
    "id": "eri-1",
    "name": [
      "Toluene",
      "甲苯"
    ],
    "basis": "def2-SVP",
    "xc": "PBE0",
    "backend": "incore",
    "aos": 138,
    "level": 3,
    "repeat": 2,
    "cap": 384.0,
    "cache": 50.961744,
    "fallback": 0,
    "error": 1.5916157281026244e-12,
    "times": {
      "native": 10.591127299998334,
      "delta": 5.975494250000338
    }
  },
  {
    "id": "eri-2",
    "name": [
      "Naphthalene",
      "萘"
    ],
    "basis": "def2-SVP",
    "xc": "PBE0",
    "backend": "direct",
    "aos": 180,
    "level": 3,
    "repeat": 2,
    "cap": 384.0,
    "cache": 115.8624,
    "fallback": 0,
    "error": 2.6147972675971687e-12,
    "times": {
      "native": 41.13288024999929,
      "delta": 19.725532349999412
    }
  },
  {
    "id": "basis-1",
    "name": [
      "Toluene",
      "甲苯"
    ],
    "basis": "cc-pVDZ",
    "xc": "PBE0",
    "backend": "df",
    "aos": 138,
    "level": 3,
    "repeat": 2,
    "cap": 384.0,
    "cache": 51.342624,
    "fallback": 0,
    "error": 1.2505552149377763e-12,
    "times": {
      "native": 9.661112849997153,
      "delta": 5.440898899996682
    }
  },
  {
    "id": "basis-2",
    "name": [
      "Toluene",
      "甲苯"
    ],
    "basis": "6-31G(d)",
    "xc": "PBE0",
    "backend": "df",
    "aos": 114,
    "level": 3,
    "repeat": 2,
    "cap": 384.0,
    "cache": 35.037216,
    "fallback": 0,
    "error": 4.547473508864641e-13,
    "times": {
      "native": 7.577820850001444,
      "delta": 4.152509550000104
    }
  },
  {
    "id": "basis-3",
    "name": [
      "Toluene",
      "甲苯"
    ],
    "basis": "6-31+G(d)",
    "xc": "PBE0",
    "backend": "df",
    "aos": 142,
    "level": 3,
    "repeat": 2,
    "cap": 384.0,
    "cache": 63.395616,
    "fallback": 0,
    "error": 2.0463630789890885e-12,
    "times": {
      "native": 9.934706399999413,
      "delta": 5.460596799999621
    }
  },
  {
    "id": "basis-4",
    "name": [
      "Toluene",
      "甲苯"
    ],
    "basis": "def2-TZVP",
    "xc": "PBE0",
    "backend": "df",
    "aos": 265,
    "level": 3,
    "repeat": 2,
    "cap": 384.0,
    "cache": 187.9221,
    "fallback": 0,
    "error": 1.0231815394945443e-12,
    "times": {
      "native": 18.871491500001866,
      "delta": 11.074004149999382
    }
  },
  {
    "id": "contacts-1",
    "name": [
      "Salicylaldehyde, OH in",
      "水杨醛 · 羟基向内"
    ],
    "basis": "def2-SVP",
    "xc": "PBE0",
    "backend": "df",
    "aos": 156,
    "level": 2,
    "repeat": 1,
    "cap": 384.0,
    "cache": 76.609728,
    "fallback": 0,
    "error": 7.389644451905042e-12,
    "times": {
      "native": 9.643268100000569,
      "delta": 5.703611800003273
    }
  },
  {
    "id": "contacts-2",
    "name": [
      "Salicylaldehyde, OH out",
      "水杨醛 · 羟基向外"
    ],
    "basis": "def2-SVP",
    "xc": "PBE0",
    "backend": "df",
    "aos": 156,
    "level": 2,
    "repeat": 1,
    "cap": 384.0,
    "cache": 76.609728,
    "fallback": 0,
    "error": 1.1823431123048067e-11,
    "times": {
      "native": 9.820690000000468,
      "delta": 6.189809800001967
    }
  },
  {
    "id": "contacts-3",
    "name": [
      "Betaine",
      "甜菜碱内盐"
    ],
    "basis": "def2-SVP",
    "xc": "PBE0",
    "backend": "df",
    "aos": 167,
    "level": 2,
    "repeat": 1,
    "cap": 384.0,
    "cache": 89.691024,
    "fallback": 0,
    "error": 1.3415046851150692e-11,
    "times": {
      "native": 12.371636500000022,
      "delta": 7.216551299999992
    }
  },
  {
    "id": "contacts-4",
    "name": [
      "Sodium acetate",
      "乙酸钠离子对"
    ],
    "basis": "def2-SVP",
    "xc": "PBE0",
    "backend": "df",
    "aos": 86,
    "level": 2,
    "repeat": 1,
    "cap": 384.0,
    "cache": 13.90448,
    "fallback": 0,
    "error": 2.4556356947869062e-11,
    "times": {
      "native": 2.3362667999972473,
      "delta": 1.6292528999983915
    }
  },
  {
    "id": "s66-1",
    "name": [
      "Uracil H-bond",
      "尿嘧啶氢键"
    ],
    "basis": "def2-SVP",
    "xc": "PBE0",
    "backend": "df",
    "aos": 264,
    "level": 2,
    "repeat": 1,
    "cap": 520.0,
    "cache": 379.14624,
    "fallback": 0,
    "error": 1.8189894035458565e-11,
    "times": {
      "native": 38.041710599994985,
      "delta": 22.20795569999609
    }
  },
  {
    "id": "s66-2",
    "name": [
      "Benzene stack",
      "苯堆积"
    ],
    "basis": "def2-SVP",
    "xc": "PBE0",
    "backend": "df",
    "aos": 228,
    "level": 2,
    "repeat": 1,
    "cap": 520.0,
    "cache": 232.056576,
    "fallback": 0,
    "error": 1.8189894035458565e-12,
    "times": {
      "native": 19.093242499999178,
      "delta": 14.228146800000104
    }
  },
  {
    "id": "s66-3",
    "name": [
      "Uracil stack",
      "尿嘧啶堆积"
    ],
    "basis": "def2-SVP",
    "xc": "PBE0",
    "backend": "df",
    "aos": 264,
    "level": 2,
    "repeat": 1,
    "cap": 520.0,
    "cache": 379.14624,
    "fallback": 0,
    "error": 5.9117155615240335e-12,
    "times": {
      "native": 38.96684000000096,
      "delta": 22.894040400002268
    }
  },
  {
    "id": "functionals-1",
    "name": [
      "Iodobenzene",
      "碘苯"
    ],
    "basis": "def2-SVP",
    "xc": "CAM-B3LYP",
    "backend": "df",
    "aos": 135,
    "level": 2,
    "repeat": 1,
    "cap": 520.0,
    "cache": 55.2582,
    "fallback": 0,
    "error": 1.750777300912887e-11,
    "times": {
      "native": 7.56991890000063,
      "delta": 5.006040000000212
    }
  },
  {
    "id": "functionals-4",
    "name": [
      "Iodobenzene",
      "碘苯"
    ],
    "basis": "def2-SVP",
    "xc": "PBE0",
    "backend": "df",
    "aos": 135,
    "level": 2,
    "repeat": 1,
    "cap": 520.0,
    "cache": 55.2582,
    "fallback": 0,
    "error": 3.183231456205249e-12,
    "times": {
      "native": 7.072425099999236,
      "delta": 4.489076600002591
    }
  },
  {
    "id": "functionals-2",
    "name": [
      "p-Nitroaniline",
      "对硝基苯胺"
    ],
    "basis": "def2-SVP",
    "xc": "WB97X",
    "backend": "df",
    "aos": 170,
    "level": 2,
    "repeat": 1,
    "cap": 520.0,
    "cache": 100.1096,
    "fallback": 0,
    "error": 1.7053025658242404e-12,
    "times": {
      "native": 15.432104700004857,
      "delta": 9.117863899999065
    }
  },
  {
    "id": "functionals-3",
    "name": [
      "p-Nitroaniline",
      "对硝基苯胺"
    ],
    "basis": "def2-SVP",
    "xc": "M06-2X",
    "backend": "df",
    "aos": 170,
    "level": 2,
    "repeat": 1,
    "cap": 520.0,
    "cache": 100.1096,
    "fallback": 1,
    "error": 1.0913936421275139e-11,
    "times": {
      "native": 24.516836599999806,
      "delta": 23.55986269999994
    }
  },
  {
    "id": "m06grid-1",
    "name": [
      "p-Nitroaniline",
      "对硝基苯胺"
    ],
    "basis": "def2-SVP",
    "xc": "M06-2X",
    "backend": "df",
    "aos": 170,
    "level": 2,
    "repeat": 1,
    "cap": 520.0,
    "cache": 100.1096,
    "fallback": 0,
    "error": 5.684341886080801e-13,
    "times": {
      "native": 25.507650999999896,
      "delta": 29.32101580000017
    }
  },
  {
    "id": "m06more-1",
    "name": [
      "p-Nitroaniline",
      "对硝基苯胺"
    ],
    "basis": "def2-SVP",
    "xc": "M06-2X",
    "backend": "df",
    "aos": 170,
    "level": 2,
    "repeat": 1,
    "cap": 520.0,
    "cache": 100.1096,
    "fallback": 0,
    "error": 1.0231815394945443e-12,
    "times": {
      "native": 27.31621250000171,
      "delta": 24.43296179999743
    }
  }
];
