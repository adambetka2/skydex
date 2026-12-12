---
id: hd-439-quadruple-refinement
name: HD 439 + Gaia DR4 4978130467754999168 · candidate 2+2 hierarchy
short_description: Gaia velocities disfavour the proposed 4.58-day orbit in this candidate 2+2 system
subtitle: Candidate 2+2 hierarchy · star B’s long orbit exceeds the observing span
claim: HD 439 and its neighbour may form a 2+2 hierarchy. At the reported geometry, if the photocentre and measured velocities trace B’s primary, its velocities strongly disfavour the proposed 4.58-day orbit. The total body count and binding remain open.
claim_type: refinement
status: candidate
kind: hierarchical-multiple-star-refinement
moving: false
discoverer: Rohan Bhatt (@risingmoonscholar)
discovered_date: '2026-12-11'
viewer: data-plot
coords:
  ra_deg: 2.202789444085473
  dec_deg: -47.060982034338345
  epoch_mjd: 57936.375
identifiers:
- Gaia DR4 4978130467754999040
- HD 439
- HIP 709
- CD-47 16
- CPD-47 6
- SAO 214978
- TYC 8022-785-1
- 2MASS J00084850-4703387
- TIC 165888725
- FK5 4017
- Gaia DR3 4978130467754999040
- Gaia DR4 4978130467754999168
- Gaia DR3 4978130467754999168
images:
  cutout: findings/assets/hd-439-quadruple-refinement/cutout.webp
  cutout_label: 2MASS Ks-band cutout (N up, E left; 40″ field centred on HD 439; star B is 7.25″ to the upper right)
  fov_arcsec: 40
  scale_label: 10″ (~1,330 AU at 132.5 pc)
summary_rows:
- label: interpretation
  value: Candidate 2+2 hierarchy · binding uncertain
  dim: 'Earlier listing: 4 robust / 5 upper (CAND_5EX_059, Skydex PR #184)'
- label: Aa+Ab
  value: P 915.7 d · e 0.145 · a₀ 3.526 mas · K₁ 5.57 km/s
  dim: RMS 1.562 → 0.074 mas · 137 transits · a₀/a₁ = 0.994
- label: candidate Ba+Bb
  value: Fit near 2,005 d · only 1,837 d observed
  dim: Partial arc · long orbit unconstrained
- label: 4.58 d test
  value: K₁ ≳ 52 km/s if the photocentre follows the primary at the reported inclination
  dim: Circular fit at fixed period · 8.6 km/s clipped · 12.4 km/s before clipping
- label: companion estimates
  value: Gaia Ab 0.389–0.417 M☉ · Bb 0.074–0.090 M☉
  dim: Bb would be 0.05–0.06 M☉ for a lower-mass primary
- label: binding
  value: 7.25″ · 961 au projected · Δvₜ = 1.41 km/s
  dim: Systemic velocity difference ≈ 2.71 ± 1.39 km/s after clipping
- label: coords
  value: RA 2.202789° · Dec -47.060982° (HD 439)
  dim: Parallax 7.488 mas (133.5 pc raw, 132.5 pc corrected)
viewer_data:
  export_pill: Free astrometric fit · Aa+Ab P = 915.74 d · e = 0.1446 · RMS = 0.0738 mas
  plot:
    mode: scatter
    x_label: Sky-plane wobble Δα* (mas, east left)
    y_label: Sky-plane wobble Δδ (mas, north up)
    equal_aspect: true
    invert_x: true
    x_ref: 0
    y_ref: 0
    legend_pos: bottom-left
    series:
    - label: Aa+Ab Keplerian fit (HD 439, P = 915.7 d)
      color: '#4da6c9'
      style: line
      points:
      - [0.3764, 0.6784]
      - [0.3751, 0.8848]
      - [0.3722, 1.0873]
      - [0.3676, 1.2851]
      - [0.3615, 1.4772]
      - [0.3537, 1.6631]
      - [0.3445, 1.8418]
      - [0.3338, 2.0127]
      - [0.3217, 2.1752]
      - [0.3083, 2.3287]
      - [0.2936, 2.4727]
      - [0.2778, 2.6069]
      - [0.2608, 2.7307]
      - [0.2429, 2.844]
      - [0.224, 2.9466]
      - [0.2043, 3.0382]
      - [0.1838, 3.1187]
      - [0.1627, 3.1881]
      - [0.141, 3.2465]
      - [0.1189, 3.2938]
      - [0.0963, 3.3301]
      - [0.0735, 3.3556]
      - [0.0504, 3.3705]
      - [0.0271, 3.375]
      - [0.0038, 3.3692]
      - [-0.0195, 3.3535]
      - [-0.0428, 3.3281]
      - [-0.066, 3.2933]
      - [-0.089, 3.2495]
      - [-0.1117, 3.1969]
      - [-0.1342, 3.1358]
      - [-0.1563, 3.0667]
      - [-0.178, 2.9898]
      - [-0.1993, 2.9056]
      - [-0.2201, 2.8143]
      - [-0.2403, 2.7163]
      - [-0.26, 2.612]
      - [-0.2792, 2.5017]
      - [-0.2976, 2.3858]
      - [-0.3155, 2.2646]
      - [-0.3326, 2.1385]
      - [-0.3491, 2.0079]
      - [-0.3647, 1.873]
      - [-0.3797, 1.7342]
      - [-0.3939, 1.5918]
      - [-0.4072, 1.4463]
      - [-0.4198, 1.2978]
      - [-0.4315, 1.1468]
      - [-0.4424, 0.9936]
      - [-0.4524, 0.8384]
      - [-0.4616, 0.6816]
      - [-0.4698, 0.5235]
      - [-0.4772, 0.3644]
      - [-0.4837, 0.2047]
      - [-0.4893, 0.0445]
      - [-0.494, -0.1157]
      - [-0.4978, -0.2757]
      - [-0.5006, -0.4352]
      - [-0.5026, -0.5939]
      - [-0.5036, -0.7515]
      - [-0.5037, -0.9077]
      - [-0.5029, -1.0623]
      - [-0.5012, -1.215]
      - [-0.4985, -1.3654]
      - [-0.4949, -1.5133]
      - [-0.4904, -1.6584]
      - [-0.4851, -1.8005]
      - [-0.4788, -1.9392]
      - [-0.4716, -2.0743]
      - [-0.4635, -2.2055]
      - [-0.4546, -2.3326]
      - [-0.4448, -2.4552]
      - [-0.4341, -2.5731]
      - [-0.4226, -2.686]
      - [-0.4103, -2.7937]
      - [-0.3972, -2.8959]
      - [-0.3833, -2.9923]
      - [-0.3685, -3.0826]
      - [-0.3531, -3.1666]
      - [-0.3369, -3.244]
      - [-0.32, -3.3147]
      - [-0.3024, -3.3782]
      - [-0.2842, -3.4343]
      - [-0.2653, -3.4829]
      - [-0.2459, -3.5237]
      - [-0.2258, -3.5564]
      - [-0.2053, -3.5808]
      - [-0.1842, -3.5967]
      - [-0.1628, -3.6039]
      - [-0.1409, -3.6022]
      - [-0.1186, -3.5914]
      - [-0.0961, -3.5714]
      - [-0.0733, -3.5419]
      - [-0.0503, -3.5029]
      - [-0.0271, -3.4542]
      - [-0.0039, -3.3958]
      - [0.0193, -3.3276]
      - [0.0425, -3.2496]
      - [0.0655, -3.1617]
      - [0.0883, -3.064]
      - [0.1109, -2.9567]
      - [0.1331, -2.8397]
      - [0.1548, -2.7133]
      - [0.176, -2.5776]
      - [0.1967, -2.433]
      - [0.2166, -2.2797]
      - [0.2357, -2.1182]
      - [0.2539, -1.9487]
      - [0.2712, -1.7719]
      - [0.2875, -1.5883]
      - [0.3026, -1.3984]
      - [0.3165, -1.2028]
      - [0.3291, -1.0024]
      - [0.3403, -0.7979]
      - [0.3501, -0.59]
      - [0.3585, -0.3796]
      - [0.3653, -0.1676]
      - [0.3705, 0.0451]
      - [0.3741, 0.2576]
      - [0.3761, 0.469]
      - [0.3764, 0.6784]
    - label: HD 439 Gaia DR4 transits (137, along-scan projections)
      color: '#d22a2a'
      style: points
      points:
      - [-0.1678, -3.5966]
      - [-0.1306, -3.6171]
      - [0.0975, -3.0787]
      - [0.0981, -3.0777]
      - [0.0797, -3.0736]
      - [0.1315, -3.0767]
      - [0.0999, -3.0025]
      - [0.1688, -2.9803]
      - [0.1089, -2.9953]
      - [0.2223, -2.2147]
      - [0.2333, -2.3106]
      - [0.3807, -0.7663]
      - [0.3614, 2.2338]
      - [0.2586, 2.7343]
      - [0.2596, 2.7428]
      - [0.2075, 3.0665]
      - [0.1533, 3.4372]
      - [0.0604, 3.3353]
      - [0.0101, 3.2782]
      - [0.0496, 3.3381]
      - [0.0738, 3.4219]
      - [0.0852, 3.4682]
      - [0.0507, 3.3435]
      - [-0.0694, 3.2445]
      - [-0.1466, 3.2831]
      - [-0.12, 3.2678]
      - [-0.1764, 3.1656]
      - [-0.1074, 3.1821]
      - [-0.2349, 2.7229]
      - [-0.2971, 2.3056]
      - [-0.2452, 2.2799]
      - [-0.3871, 1.8186]
      - [-0.3045, 1.936]
      - [-0.4373, 0.614]
      - [-0.4476, 0.6056]
      - [-0.4563, 0.6017]
      - [-0.4741, 0.5935]
      - [-0.4226, 0.6045]
      - [-0.3832, 0.6094]
      - [-0.4417, 0.5943]
      - [-0.505, 0.5771]
      - [-0.4826, 0.5803]
      - [-0.5545, 0.5632]
      - [-0.4169, 0.5877]
      - [-0.4053, 0.5836]
      - [-0.4172, 0.5773]
      - [-0.4689, 0.5678]
      - [-0.3994, 0.5737]
      - [-0.5934, 0.5464]
      - [-0.3938, 0.5679]
      - [-0.5475, 0.5487]
      - [-0.4127, 0.5595]
      - [-0.4178, 0.5572]
      - [-0.5077, 0.5456]
      - [-0.3662, 0.5501]
      - [-0.5068, 0.5398]
      - [-0.5924, 0.5328]
      - [-0.5202, 0.5348]
      - [-0.4669, 0.5333]
      - [-0.4748, 0.5315]
      - [-0.548, 0.5272]
      - [-0.4923, 0.5264]
      - [-0.504, 0.5231]
      - [-0.3825, 0.5201]
      - [-0.5433, 0.5195]
      - [-0.504, 0.5171]
      - [-0.4785, 0.5128]
      - [-0.3748, 0.5061]
      - [-0.4345, 0.5049]
      - [-0.4857, 0.5067]
      - [-0.5626, 0.5094]
      - [-0.5323, 0.5057]
      - [-0.5593, 0.5055]
      - [-0.3599, 0.4837]
      - [-0.4981, 0.4947]
      - [-0.4218, 0.484]
      - [-0.6079, 0.5048]
      - [-0.4913, 0.4841]
      - [-0.4718, -0.5383]
      - [-0.5005, -0.5405]
      - [-0.4934, -1.6006]
      - [-0.3664, -3.0873]
      - [-0.4342, -3.0213]
      - [-0.2524, -3.2287]
      - [-0.2748, -3.2327]
      - [-0.2609, -3.5973]
      - [-0.2646, -3.6171]
      - [-0.1763, -3.5832]
      - [-0.2329, -3.5352]
      - [-0.0943, -3.5698]
      - [-0.0836, -3.5563]
      - [0.0964, -2.9992]
      - [0.1896, -2.9666]
      - [0.0272, -3.0183]
      - [0.0861, -2.998]
      - [0.126, -2.9823]
      - [0.1332, -2.7202]
      - [0.1671, -2.757]
      - [0.1523, -2.7367]
      - [0.1879, -2.7769]
      - [-0.2931, -1.9047]
      - [0.1846, -1.9457]
      - [0.3172, -1.1382]
      - [0.3139, -0.5912]
      - [0.3254, 1.9048]
      - [0.3781, 1.818]
      - [0.287, 2.2747]
      - [0.2129, 2.806]
      - [0.2554, 2.9392]
      - [0.1383, 3.2574]
      - [0.1035, 3.3201]
      - [0.1629, 3.2111]
      - [0.1553, 3.2247]
      - [0.1346, 3.4224]
      - [0.1033, 3.3869]
      - [0.0674, 3.3472]
      - [0.0416, 3.3204]
      - [-0.153, 3.1865]
      - [-0.0975, 3.2014]
      - [-0.1636, 2.9657]
      - [-0.322, 2.5973]
      - [-0.2742, 2.586]
      - [-0.332, 2.0388]
      - [-0.3487, 2.0115]
      - [-0.3739, 1.7371]
      - [-0.4748, -0.2477]
      - [-0.4906, -0.2003]
      - [-0.4756, -0.6554]
      - [-0.4543, -0.6588]
      - [-0.5155, -1.3604]
      - [-0.4899, -1.9181]
      - [-0.4901, -1.9189]
      - [-0.3238, -3.301]
      - [-0.3495, -3.2142]
      - [-0.1905, -3.4811]
      - [-0.258, -3.475]
      - [-0.1613, -3.5396]
    - label: Ba+Bb Keplerian fit (star B, P = 2,005 d, longer than the data span)
      color: '#e0a030'
      style: line
      points:
      - [1.245, -0.9484]
      - [1.3117, -0.868]
      - [1.3723, -0.7836]
      - [1.4263, -0.6954]
      - [1.4736, -0.6039]
      - [1.5141, -0.5097]
      - [1.5477, -0.4131]
      - [1.5741, -0.3146]
      - [1.5936, -0.2147]
      - [1.606, -0.1138]
      - [1.6114, -0.0125]
      - [1.61, 0.0889]
      - [1.6019, 0.1899]
      - [1.5873, 0.2902]
      - [1.5664, 0.3893]
      - [1.5394, 0.4869]
      - [1.5066, 0.5826]
      - [1.4683, 0.6763]
      - [1.4247, 0.7675]
      - [1.3761, 0.856]
      - [1.3229, 0.9416]
      - [1.2653, 1.0241]
      - [1.2036, 1.1033]
      - [1.1381, 1.1791]
      - [1.0693, 1.2513]
      - [0.9972, 1.3198]
      - [0.9223, 1.3845]
      - [0.8448, 1.4454]
      - [0.765, 1.5022]
      - [0.6831, 1.5551]
      - [0.5995, 1.604]
      - [0.5144, 1.6488]
      - [0.428, 1.6896]
      - [0.3405, 1.7262]
      - [0.2523, 1.7588]
      - [0.1635, 1.7874]
      - [0.0743, 1.8119]
      - [-0.0151, 1.8325]
      - [-0.1044, 1.849]
      - [-0.1935, 1.8616]
      - [-0.2822, 1.8704]
      - [-0.3703, 1.8753]
      - [-0.4577, 1.8764]
      - [-0.5441, 1.8739]
      - [-0.6295, 1.8676]
      - [-0.7137, 1.8578]
      - [-0.7966, 1.8444]
      - [-0.8779, 1.8276]
      - [-0.9576, 1.8073]
      - [-1.0356, 1.7838]
      - [-1.1116, 1.757]
      - [-1.1857, 1.7271]
      - [-1.2577, 1.694]
      - [-1.3274, 1.658]
      - [-1.3948, 1.619]
      - [-1.4597, 1.5772]
      - [-1.5221, 1.5327]
      - [-1.5819, 1.4855]
      - [-1.6389, 1.4357]
      - [-1.6931, 1.3834]
      - [-1.7443, 1.3288]
      - [-1.7926, 1.2718]
      - [-1.8377, 1.2127]
      - [-1.8797, 1.1515]
      - [-1.9185, 1.0883]
      - [-1.9539, 1.0232]
      - [-1.9858, 0.9563]
      - [-2.0144, 0.8877]
      - [-2.0393, 0.8176]
      - [-2.0607, 0.746]
      - [-2.0783, 0.6731]
      - [-2.0923, 0.5989]
      - [-2.1024, 0.5237]
      - [-2.1087, 0.4475]
      - [-2.111, 0.3705]
      - [-2.1094, 0.2928]
      - [-2.1038, 0.2146]
      - [-2.0941, 0.1359]
      - [-2.0803, 0.057]
      - [-2.0625, -0.0221]
      - [-2.0404, -0.1011]
      - [-2.0142, -0.1799]
      - [-1.9838, -0.2583]
      - [-1.9491, -0.3362]
      - [-1.9103, -0.4133]
      - [-1.8672, -0.4896]
      - [-1.8199, -0.5647]
      - [-1.7684, -0.6385]
      - [-1.7128, -0.7108]
      - [-1.653, -0.7814]
      - [-1.5891, -0.8501]
      - [-1.5213, -0.9166]
      - [-1.4495, -0.9808]
      - [-1.3738, -1.0423]
      - [-1.2944, -1.101]
      - [-1.2114, -1.1567]
      - [-1.1249, -1.2089]
      - [-1.035, -1.2577]
      - [-0.9421, -1.3026]
      - [-0.8461, -1.3434]
      - [-0.7475, -1.3799]
      - [-0.6464, -1.4119]
      - [-0.5431, -1.439]
      - [-0.4379, -1.4612]
      - [-0.3312, -1.4781]
      - [-0.2232, -1.4896]
      - [-0.1144, -1.4954]
      - [-0.0052, -1.4954]
      - [0.1041, -1.4896]
      - [0.213, -1.4776]
      - [0.3209, -1.4595]
      - [0.4275, -1.4352]
      - [0.5323, -1.4047]
      - [0.6346, -1.368]
      - [0.7342, -1.3252]
      - [0.8304, -1.2763]
      - [0.9228, -1.2216]
      - [1.0109, -1.1612]
      - [1.0942, -1.0953]
      - [1.1724, -1.0243]
      - [1.245, -0.9484]
    - label: Star B Gaia DR4 transits (139, along-scan projections)
      color: '#8a6fd6'
      style: points
      points:
      - [-1.8911, 1.5269]
      - [-1.8967, 1.135]
      - [-1.7557, 1.3166]
      - [-1.8839, 1.098]
      - [-1.727, 1.0828]
      - [-2.0285, 1.1096]
      - [-1.9595, 1.1033]
      - [-1.8463, 1.103]
      - [-1.7801, 1.1236]
      - [-1.7693, 1.1284]
      - [-1.8956, 1.0877]
      - [-1.9972, 0.8068]
      - [-2.0054, 0.8793]
      - [-1.9692, 0.8555]
      - [-2.0748, 0.1166]
      - [-2.0975, -0.2413]
      - [-2.0701, -0.0662]
      - [-1.9831, -0.1654]
      - [-1.9507, -0.3373]
      - [-1.8306, -0.2007]
      - [-1.9307, -0.346]
      - [-1.917, -0.2994]
      - [-1.9416, -0.3877]
      - [-1.9104, -0.2736]
      - [-1.8531, -0.5579]
      - [-1.84, -0.565]
      - [-1.9251, -0.524]
      - [-1.8158, -0.636]
      - [-1.6168, -0.5868]
      - [-1.6445, -0.9801]
      - [-1.5719, -0.8961]
      - [-1.5414, -0.9104]
      - [-1.3114, -0.9056]
      - [-0.9757, -1.2048]
      - [-1.019, -1.2195]
      - [-1.0065, -1.2169]
      - [-1.0464, -1.2285]
      - [-1.0646, -1.2334]
      - [-1.0381, -1.2282]
      - [-1.1574, -1.2553]
      - [-1.0682, -1.2362]
      - [-1.1976, -1.263]
      - [-1.1075, -1.2448]
      - [-1.2236, -1.2665]
      - [-1.1715, -1.2562]
      - [-1.3255, -1.2818]
      - [-1.0558, -1.2374]
      - [-1.3316, -1.2789]
      - [-1.2937, -1.271]
      - [-1.4713, -1.2933]
      - [-1.2411, -1.2615]
      - [-1.3312, -1.271]
      - [-1.109, -1.246]
      - [-1.122, -1.2473]
      - [-1.1538, -1.2497]
      - [-1.005, -1.2381]
      - [-0.9777, -1.2377]
      - [-0.9789, -1.2385]
      - [-1.1118, -1.2462]
      - [-0.9196, -1.2384]
      - [-1.1015, -1.2457]
      - [-0.9658, -1.2444]
      - [-0.7415, -1.2441]
      - [-0.8928, -1.2474]
      - [-0.9225, -1.2481]
      - [-1.0638, -1.2465]
      - [-0.8319, -1.254]
      - [-1.0607, -1.2472]
      - [-0.9877, -1.251]
      - [-0.9995, -1.2515]
      - [-1.0948, -1.2455]
      - [-1.1273, -1.2428]
      - [-1.0368, -1.2503]
      - [-1.0614, -1.2485]
      - [-0.9846, -1.2566]
      - [-1.1056, -1.2437]
      - [-1.0107, -1.2552]
      - [-1.1554, -1.2365]
      - [-1.0956, -1.2442]
      - [-0.6606, -1.3703]
      - [-0.5068, -1.3679]
      - [-0.2266, -1.6408]
      - [0.2502, -1.5577]
      - [0.2878, -1.5937]
      - [0.0819, -1.4977]
      - [0.0707, -1.5]
      - [0.5596, -1.173]
      - [0.5441, -1.2552]
      - [0.7265, -1.3324]
      - [0.632, -1.2522]
      - [0.8066, -1.3248]
      - [0.7908, -1.343]
      - [1.401, -0.9471]
      - [1.2617, -0.9954]
      - [1.3062, -0.9817]
      - [1.1405, -1.0352]
      - [1.2438, -1.0028]
      - [1.2144, -0.9212]
      - [1.1398, -0.8357]
      - [1.1778, -0.8753]
      - [1.2868, -0.7467]
      - [1.3942, -0.7559]
      - [1.4974, -0.5531]
      - [1.5528, -0.4989]
      - [1.6416, 0.043]
      - [1.6569, 0.0187]
      - [1.6038, 0.2121]
      - [1.5416, 0.3756]
      - [1.5832, 0.5041]
      - [1.5837, 0.4649]
      - [1.5461, 0.5309]
      - [1.5592, 0.5036]
      - [1.5014, 0.6104]
      - [1.4154, 0.7323]
      - [1.3302, 0.6387]
      - [1.441, 0.7635]
      - [1.4076, 0.7285]
      - [1.0534, 1.014]
      - [1.1816, 1.0504]
      - [1.1255, 1.2404]
      - [1.0994, 1.3217]
      - [0.877, 1.3365]
      - [1.1318, 1.2823]
      - [0.8617, 1.4682]
      - [0.9309, 1.5792]
      - [0.706, 1.663]
      - [0.7602, 1.5318]
      - [0.2298, 1.9406]
      - [0.3051, 1.6942]
      - [0.4348, 1.7625]
      - [0.0929, 1.7923]
      - [-0.1035, 1.6217]
      - [-0.184, 1.8589]
      - [-0.2572, 2.0439]
      - [-0.7129, 1.9242]
      - [-0.6667, 1.7661]
      - [-0.8761, 1.8502]
      - [-0.6193, 1.8251]
      - [-1.0246, 1.6543]
    annotations:
    - x: 0.0
      y: 0.0
      text: orbital focus (each star on its own centre)
      align: left
reproduce:
  command: python3 findings/code/hd-439-quadruple-refinement/verify_orbit.py
  files:
  - path: findings/code/hd-439-quadruple-refinement/verify_orbit.py
    label: Astrometric fits, velocity tests before and after clipping, conditional masses and stability estimates
  - path: findings/code/hd-439-quadruple-refinement/results.json
    label: Gaia DR4 transits, velocities and orbital fits for both stars
  repo: null
  data_inputs: Public ESA Gaia DR3 (gaia_source) and Gaia DR4 (gaia_source, nss_two_body_orbit, nss_multiple_orbits, nss_masses, rvs_two_body_orbit, EPOCH_ASTROMETRY, RvsEpochParametersSingle), and 2MASS Ks-band Atlas imaging (CDS HiPS, resampled by hips2fits)
credit:
  observed_by: ESA Gaia DR3 and DR4, 2MASS
  measured_by: Rohan Bhatt
  found_by: 'Ricardo Pinho (@rpinho), Skydex findings/gaia-dr4-exotic-multiples.md (CAND_5EX_059, PR #184); ESA Gaia DR4 nss_two_body_orbit and nss_multiple_orbits'
data:
  survey: Gaia DR4 epoch astrometry and velocities, Gaia DR3 and DR4 non-single-star tables, 2MASS
  release: DR4
  usage_rules: public archive
known_check:
  date: '2026-12-11'
  sources:
  - SIMBAD (Harvard CfA mirror)
  - Gaia DR3 and DR4 gaia_source
  - Gaia DR4 nss_two_body_orbit
  - Gaia DR4 nss_multiple_orbits
  - Gaia DR4 nss_masses
  - Gaia DR4 RVS orbit tables
  - WDS
  - Tokovinin 2018 MSC (VizieR)
  - SB9
  - Hipparcos
  - Geneva-Copenhagen survey
  - Gaia-Hipparcos proper-motion anomaly (Kervella et al. 2022; Brandt EDR3)
  - Zenodo
  - arXiv
  - Skydex
  result: 'Already listed on Skydex: findings/gaia-dr4-exotic-multiples.md, CAND_5EX_059 (Ricardo Pinho, PR #184, merged 2026-12-10), lists HD 439 as 4 robust / 5 upper stars. HD 439 was a known accelerating star (proper-motion anomaly S/N 53) with no published orbit before Gaia DR4. SIMBAD gives it no multiplicity type; no entry in WDS, the 2018 MSC, SB9 or Hipparcos multiplicity flags; no Zenodo or arXiv hit. Not checked: the El-Badry et al. 2021 table and Tokovinin''s live MSC (CDS was unreachable). The velocity test disfavours the proposed short orbit under the stated assumptions.'
reported_to: not yet
---
## Credit and prior listing

[Skydex PR #184](https://github.com/macrogrants/skydex/pull/184) listed HD 439 and its neighbour as `CAND_5EX_059`, with **four robust components and a possible fifth**. It left the 4.58-day signal on B open pending a velocity test. That listing called the long-period companion Bc. Here Ba+Bb denotes the candidate long-period pair on B.

The orbits themselves are ESA's. Gaia DR4 `nss_two_body_orbit` published the 915-day orbit of HD 439 (`Orbital`, `OrbitalAlternative` and `SB1` rows), the ~1,973-day orbit of B, and `nss_multiple_orbits` published B's `OrbitalAlternativeMultiple` solution with the 2,022-day outer and 4.58-day inner periods. `nss_masses` published the companion masses. What this page adds is an independent refit of both stars' epoch data and a radial-velocity test of the 4.58-day orbit.

## Evidence

**HD 439 (Aa+Ab).** Binning Gaia DR4 epoch astrometry per transit with ESA's recipe gives **137 transits over 1,837 days**. A single-star fit leaves an along-scan RMS of **1.562 mas**; one Keplerian brings it to **0.074 mas** (P = 915.7 d, e = 0.145, a₀ = **3.526 mas**; ESA: 915.2 d, 0.144, 3.533 mas). With a common jitter of 0.042 mas the Keplerian beats a nine-parameter jerk model by ΔBIC = 72,128, and scan-angle harmonics add nothing (ΔBIC = +27 for the worse). Gaia's own 80 epoch velocities, fitted independently as a single-lined orbit (P = 918.5 ± 4.2 d, e = 0.123, ω = 292°), give **K₁ = 5.57 ± 0.06 km/s** (ESA SB1: 5.58 km/s) with 0.57 km/s RMS, against 4.07 km/s scatter for a constant velocity.

**Mass and light of Ab.** With ESA's inclination (96.9°) the velocity orbit has a₁ = 0.470 AU = 3.549 mas, so the photocentre orbit matches the primary's own motion (**a₀/a₁ = 0.994**) and the companion adds almost no light (ESA's flux ratio is 0.000 ± 0.004). For M₁ = 1.60 M☉ the companion mass is **0.40 M☉** (ESA `nss_masses`: 0.403, range 0.389–0.417). Either a white dwarf or an M dwarf could be faint enough relative to Aa to fit the measured orbit.

**Star B (candidate Ba+Bb).** The fitted period of **2,005 days exceeds the 1,837 days observed**. The data favour orbital curvature over a jerk model with scan-angle harmonics (ΔBIC = 336.5 at a common jitter of 0.126 mas), but the long orbit remains unconstrained beyond the observed arc. Gaia’s two solutions give 1,973 and 2,022 days. The predicted velocity amplitude of about 0.7 km/s is small compared with B’s median error of 6.8 km/s.

If Bb contributes negligible light, the fit gives 0.05–0.06 M☉ for a primary of 0.45–0.55 M☉. Gaia’s `nss_masses` gives 0.074–0.090 M☉ with its adopted primary of 0.94 M☉.

**Is star B's orbit an artefact of HD 439's glare?** Glare could affect the astrometry. Gaia flags B's astrometry (`astrometric_scan_angle` significance 7.28, amplitude/error 6.87) and its photometry (significance 6.04, with a variability period of about 183 d, half a year, a scanning-law signature), because B sits 7.25″ from a G = 7.7 star. But fitting scan-angle harmonics to the residuals of the orbit fit leaves a signal of only **0.039 mas** (Δχ² = 24.9), about 1/48 of the 1.9 mas orbit, and harmonics cannot absorb the orbit (the harmonics-plus-orbit model is worse by ΔBIC = 34).

**Testing the proposed fifth orbit.** Gaia’s `OrbitalAlternativeMultiple` solution gives B an inner period of 4.58170785 days, a photocentre semimajor axis of 0.167 ± 0.027 mas and an inclination of 96° ± 11°. At the nominal inclination and corrected parallax of 7.586 mas, a photocentre that follows the measured primary implies **K₁ ≳ 52 km/s** even for a circular orbit. This estimate depends on which star supplies the light and the measured velocities.

At that exact period, a weighted circular fit gives **12.4 km/s** with all 49 valid velocities and **8.6 km/s** with the 41 left after clipping. The cleaned sample has a standard deviation of 12.0 km/s. Adding a 25 km/s circular signal to the cleaned velocities raises χ² from 89 to at least 160 across 720 trial phases.

The velocities strongly disfavour the proposed amplitude under these assumptions. Clipping precedes the injection test and can remove large excursions. The test leaves other inclinations, eccentric velocity curves, flux ratios, blended spectra and additional bodies open.

**Could the pairs be bound?** At 132.5 pc the 7.25″ separation corresponds to 961 au in projection. The tangential speed difference is 1.41 km/s. For an assumed total mass of 2.6 M☉ the escape speed at that projected distance is 2.20 km/s, leaving at most about 1.69 km/s for the radial difference. The clipped systemic velocities differ by about **2.71 ± 1.39 km/s**. More precise systemic velocities that put the relative speed above the escape speed would rule out the common hierarchy.

The stability estimates assume a bound outer orbit. For the adopted separation and an outer eccentricity of 0.9, the Mardling–Aarseth margins are 6.5 for Aa+Ab and 3.5 for Ba+Bb. The actual outer orbit is unknown.

## Limitations and open questions

- **Ba+Bb comes from astrometry only.** Its period exceeds the data span, its inclination is poorly constrained, and its velocity signal (~0.7 km/s) is below Gaia's per-epoch errors. Gaia DR5 or a few precise velocities over several years would tighten it.
- **Short-period test.** Precise, phase-resolved spectra of B could separate blended lines and test the proposed velocity curve without clipping on velocity.
- **Light from Ab and Bb is not measured.** Ab's light is below ESA's limit, which cannot tell a white dwarf from an M dwarf; Bb's light is unconstrained.
- **A faint neighbour is unverified.** Gaia DR4 4978130467756029696 (G = 13.4, 1.42″ from HD 439, a 2-parameter solution, absent from DR3 and DR2) is most likely spurious next to a G = 7.7 star. It is not counted; if real it would be a third body near Aa at about 190 AU. High-contrast imaging would settle it.
- **Aa+Ab `OrbitalAlternative` is not an extra body.** It is the same 915-day orbit in a different parameterisation (P = 915.15 d, a₀ = 3.533 mas).
- **Method notes.** Fits use every archive-valid transit, weighted by its error, with one common jitter per star (solved so that the Keplerian model has χ²/dof = 1). Velocity cleaning uses ESA's outlier flag and a 4σ cut about the median. The injection test uses a 720-phase grid at ESA's period; a random-phase version gives similar medians. The look-elsewhere result for the inner astrometric signal is recorded from the fit script and is not repeated in `verify_orbit.py`.

## Cutout

The image is a 40″ 2MASS Ks-band field from the Atlas imaging (CDS hips2fits resampling), with north up and east left, centred on HD 439. Star B is the faint source 7.25″ away at position angle 327° (upper right). At G = 7.7 HD 439 is at or near the Atlas saturation limit: its core is not photometric, and 6 pixels sit within 2% of the image maximum. The faint smudges directly above and below HD 439 match no Gaia DR4 source and lie along the star's vertical axis, so they are treated as artefacts of the saturated core, not as sources. The neighbour listed under Limitations (1.42″ from HD 439) lies inside the saturated core and is not resolved here. The positions come from Gaia DR4 propagated back to 2000.0; the exact 2MASS epoch of this tile was not retrieved. The 10″ bar is about 1,330 AU.

## Reproduce

`python3 findings/code/hd-439-quadruple-refinement/verify_orbit.py` recomputes the orbit comparisons, circular fits at the reported period, injection tests and conditional binding and stability estimates from the Gaia epoch data in `results.json`.

## Corrections

- **2026-12-11:** The earlier claim of exactly four bound stars assumed that the photocentre followed the velocity source for every flux ratio. The velocity test disfavours one proposed orbit under specific assumptions. The published 8.8 km/s fit used a nearby period of 4.5840 days. At the catalogue period the amplitudes are 8.6 km/s after clipping and 12.4 km/s before clipping. B’s long orbit exceeds the observed span, and binding and stability remain conditional.
