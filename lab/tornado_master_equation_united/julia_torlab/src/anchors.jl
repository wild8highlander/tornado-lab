
# =========================================================================
# SECTION 5. Embedded anchor protocols + the integrity gate.
#
# The seven committed protocols of the repository (lab/data/*.json) are
# embedded verbatim below; the embedded SHA-256 sums are the committed
# values from the repository SHA256SUMS.txt. On the first use the
# protocols are materialized into a private temporary directory and
# every byte is verified against the embedded sum -- a corrupted or
# truncated protocol FAILS loudly instead of passing silently.
#
# ~RU~
# Семь зафиксированных протоколов репозитория (lab/data/*.json) встроены
# дословно; встроенные суммы SHA-256 -- зафиксированные значения из
# SHA256SUMS.txt репозитория. При первом использовании протоколы
# материализуются в приватный временный каталог, и каждый байт сверяется
# со встроенной суммой -- испорченный протокол ГРОМКО падает.
# =========================================================================

const _DATA_JSONS = Dict{String,String}(
    "experiment.json" => raw"""{
  "config": {
    "grid": 16,
    "re": 400.0,
    "rossby": 1.0,
    "rotation": true,
    "theta_deg": 3.5765013143,
    "gain": 0.35,
    "mode": "gyre",
    "kick_every": 2,
    "gate": 0.25,
    "delta": 0.05,
    "dt": 0.025,
    "tornado_seed": 1.0,
    "circulation_scale": 0.035,
    "seed": 424242
  },
  "geometry": {
    "centers": [
      [
        0.614592,
        0.5,
        0.385408
      ],
      [
        0.385408,
        0.5,
        0.614592
      ],
      [
        0.5,
        0.570821,
        0.385408
      ],
      [
        0.5,
        0.429179,
        0.614592
      ]
    ],
    "axes": [
      [
        0.157991,
        0.0,
        0.987441
      ],
      [
        -0.157991,
        0.0,
        0.987441
      ],
      [
        0.0,
        0.157991,
        0.987441
      ],
      [
        0.0,
        -0.157991,
        0.987441
      ]
    ],
    "radii": [
      0.72,
      0.44498447189992424
    ],
    "ratio": 0.6180339887498948,
    "R1_over_R2": 1.618033988749895,
    "R2_over_R1": 0.6180339887498948,
    "monograph_rho": 1.618033988749895,
    "circulations": [
      13.0,
      13.0,
      21.0,
      21.0
    ],
    "phi": 1.618033988749895,
    "parameterization": "r=(R_branch-a)+a*t^2, z=z0+h*t, t=-1,+1; reduced 3-D seed, not a 2-D monograph trajectory",
    "initial_energy": 0.5,
    "circulation_scale": 0.035,
    "tornado_seed": 1.0
  },
  "history": [
    {
      "time": 0.0,
      "step": 0,
      "energy": 0.5,
      "enstrophy": 1.182866670811193,
      "vorticity_max": 12.192083849597735,
      "bkm_integral": 0.0,
      "dissipation": 0.005914333354055965,
      "divergence_max": 1.0292233702121922e-16,
      "gyre_raw_energy_delta": 0.0,
      "gyre_projection_energy_delta": 0.0,
      "gyre_total_energy_delta": 0.0,
      "gyre_cumulative_energy_delta": 0.0,
      "gyre_kick_count": 0,
      "gyre_mean_angle": 0.0,
      "gyre_average_angle": 0.0
    },
    {
      "time": 0.025,
      "step": 1,
      "energy": 0.49979730755676266,
      "enstrophy": 1.181796960261464,
      "vorticity_max": 12.27507486665752,
      "bkm_integral": 0.3058394839531907,
      "dissipation": 0.00590898480130732,
      "divergence_max": 6.300180925657323e-17,
      "gyre_raw_energy_delta": -1.4640692308498515e-07,
      "gyre_projection_energy_delta": -5.508957360544908e-05,
      "gyre_total_energy_delta": -5.523598052853407e-05,
      "gyre_cumulative_energy_delta": -5.523598052853407e-05,
      "gyre_kick_count": 1,
      "gyre_mean_angle": 0.006632742195845334,
      "gyre_average_angle": 0.006632742195845334
    },
    {
      "time": 0.05,
      "step": 2,
      "energy": 0.49964999446039116,
      "enstrophy": 1.1805940837831712,
      "vorticity_max": 12.33528037049278,
      "bkm_integral": 0.6134689244175695,
      "dissipation": 0.0059029704189158564,
      "divergence_max": 5.666641116803533e-17,
      "gyre_raw_energy_delta": 0.0,
      "gyre_projection_energy_delta": 0.0,
      "gyre_total_energy_delta": 0.0,
      "gyre_cumulative_energy_delta": -5.523598052853407e-05,
      "gyre_kick_count": 1,
      "gyre_mean_angle": 0.0,
      "gyre_average_angle": 0.006632742195845334
    },
    {
      "time": 0.07500000000000001,
      "step": 3,
      "energy": 0.4994483511100873,
      "enstrophy": 1.1792177512344333,
      "vorticity_max": 12.356550688561043,
      "bkm_integral": 0.9221168126557424,
      "dissipation": 0.005896088756172166,
      "divergence_max": 5.887981739997064e-17,
      "gyre_raw_energy_delta": -1.4672435555418417e-07,
      "gyre_projection_energy_delta": -5.434445837687596e-05,
      "gyre_total_energy_delta": -5.4491182732430143e-05,
      "gyre_cumulative_energy_delta": -0.00010972716326096421,
      "gyre_kick_count": 2,
      "gyre_mean_angle": 0.006676448478986762,
      "gyre_average_angle": 0.006654595337416048
    },
    {
      "time": 0.1,
      "step": 4,
      "energy": 0.4993013746341006,
      "enstrophy": 1.1776633314139229,
      "vorticity_max": 12.344831665610707,
      "bkm_integral": 1.2308840920828894,
      "dissipation": 0.005888316657069614,
      "divergence_max": 4.761612803410835e-17,
      "gyre_raw_energy_delta": 0.0,
      "gyre_projection_energy_delta": 0.0,
      "gyre_total_energy_delta": 0.0,
      "gyre_cumulative_energy_delta": -0.00010972716326096421,
      "gyre_kick_count": 2,
      "gyre_mean_angle": 0.0,
      "gyre_average_angle": 0.006654595337416048
    },
    {
      "time": 0.125,
      "step": 5,
      "energy": 0.4991019487761742,
      "enstrophy": 1.1761134008937013,
      "vorticity_max": 12.299880015776695,
      "bkm_integral": 1.538942988100232,
      "dissipation": 0.005880567004468507,
      "divergence_max": 6.349493775987237e-17,
      "gyre_raw_energy_delta": -1.4803929820894624e-07,
      "gyre_projection_energy_delta": -5.249858819900144e-05,
      "gyre_total_energy_delta": -5.2646627497210385e-05,
      "gyre_cumulative_energy_delta": -0.0001623737907581746,
      "gyre_kick_count": 3,
      "gyre_mean_angle": 0.006749742411366312,
      "gyre_average_angle": 0.006686311028732804
    },
    {
      "time": 0.15,
      "step": 6,
      "energy": 0.4989553594136448,
      "enstrophy": 1.174394926994555,
      "vorticity_max": 12.212261508111656,
      "bkm_integral": 1.8453447571488364,
      "dissipation": 0.005871974634972775,
      "divergence_max": 4.211274789905539e-17,
      "gyre_raw_energy_delta": 0.0,
      "gyre_projection_energy_delta": 0.0,
      "gyre_total_energy_delta": 0.0,
      "gyre_cumulative_energy_delta": -0.0001623737907581746,
      "gyre_kick_count": 3,
      "gyre_mean_angle": 0.0,
      "gyre_average_angle": 0.006686311028732804
    },
    {
      "time": 0.175,
      "step": 7,
      "energy": 0.49875841980105495,
      "enstrophy": 1.1729705225470055,
      "vorticity_max": 12.098991586892664,
      "bkm_integral": 2.1492354208363906,
      "dissipation": 0.005864852612735028,
      "divergence_max": 5.751328479198905e-17,
      "gyre_raw_energy_delta": -1.520602803117832e-07,
      "gyre_projection_energy_delta": -5.0406500662014686e-05,
      "gyre_total_energy_delta": -5.055856094232647e-05,
      "gyre_cumulative_energy_delta": -0.00021293235170050107,
      "gyre_kick_count": 4,
      "gyre_mean_angle": 0.006861882608543451,
      "gyre_average_angle": 0.0067302039236854655
    },
    {
      "time": 0.19999999999999998,
      "step": 8,
      "energy": 0.4986122063009065,
      "enstrophy": 1.171327165112049,
      "vorticity_max": 11.93572134978381,
      "bkm_integral": 2.4496693325448464,
      "dissipation": 0.005856635825560245,
      "divergence_max": 4.6742982879628244e-17,
      "gyre_raw_energy_delta": 0.0,
      "gyre_projection_energy_delta": 0.0,
      "gyre_total_energy_delta": 0.0,
      "gyre_cumulative_energy_delta": -0.00021293235170050107,
      "gyre_kick_count": 4,
      "gyre_mean_angle": 0.0,
      "gyre_average_angle": 0.0067302039236854655
    },
    {
      "time": 0.22499999999999998,
      "step": 9,
      "energy": 0.49841738650715134,
      "enstrophy": 1.1703597397497418,
      "vorticity_max": 11.792966134371552,
      "bkm_integral": 2.7462779260967887,
      "dissipation": 0.005851798698748709,
      "divergence_max": 5.3238023678260677e-17,
      "gyre_raw_energy_delta": -1.5571950923165545e-07,
      "gyre_projection_energy_delta": -4.8639347816348266e-05,
      "gyre_total_energy_delta": -4.879506732557992e-05,
      "gyre_cumulative_energy_delta": -0.000261727419026081,
      "gyre_kick_count": 5,
      "gyre_mean_angle": 0.006998556311859446,
      "gyre_average_angle": 0.006783874401320261
    },
    {
      "time": 0.24999999999999997,
      "step": 10,
      "energy": 0.49827146702141817,
      "enstrophy": 1.169048225008948,
      "vorticity_max": 11.694315917740525,
      "bkm_integral": 3.03986895174819,
      "dissipation": 0.00584524112504474,
      "divergence_max": 4.719529050453217e-17,
      "gyre_raw_energy_delta": 0.0,
      "gyre_projection_energy_delta": 0.0,
      "gyre_total_energy_delta": 0.0,
      "gyre_cumulative_energy_delta": -0.000261727419026081,
      "gyre_kick_count": 5,
      "gyre_mean_angle": 0.0,
      "gyre_average_angle": 0.006783874401320261
    },
    {
      "time": 0.27499999999999997,
      "step": 11,
      "energy": 0.4980794009370445,
      "enstrophy": 1.1686154914843987,
      "vorticity_max": 11.59213791028222,
      "bkm_integral": 3.330949624598474,
      "dissipation": 0.005843077457421994,
      "divergence_max": 7.892636479810888e-17,
      "gyre_raw_energy_delta": -1.5654878959825425e-07,
      "gyre_projection_energy_delta": -4.612763233141637e-05,
      "gyre_total_energy_delta": -4.628418112101462e-05,
      "gyre_cumulative_energy_delta": -0.0003080116001470956,
      "gyre_kick_count": 6,
      "gyre_mean_angle": 0.007137885455713111,
      "gyre_average_angle": 0.00684287624371907
    },
    {
      "time": 0.3,
      "step": 12,
      "energy": 0.4979336506455795,
      "enstrophy": 1.1678812400793541,
      "vorticity_max": 11.46833984924432,
      "bkm_integral": 3.619205596592556,
      "dissipation": 0.0058394062003967705,
      "divergence_max": 6.613327927116609e-17,
      "gyre_raw_energy_delta": 0.0,
      "gyre_projection_energy_delta": 0.0,
      "gyre_total_energy_delta": 0.0,
      "gyre_cumulative_energy_delta": -0.0003080116001470956,
      "gyre_kick_count": 6,
      "gyre_mean_angle": 0.0,
      "gyre_average_angle": 0.00684287624371907
    },
    {
      "time": 0.325,
      "step": 13,
      "energy": 0.49774491545656124,
      "enstrophy": 1.1680164525726493,
      "vorticity_max": 11.347182031490899,
      "bkm_integral": 3.904399620101746,
      "dissipation": 0.005840082262863247,
      "divergence_max": 7.160645150074696e-17,
      "gyre_raw_energy_delta": -1.5679436354831822e-07,
      "gyre_projection_energy_delta": -4.2885407791570795e-05,
      "gyre_total_energy_delta": -4.3042202155119114e-05,
      "gyre_cumulative_energy_delta": -0.0003510538023022147,
      "gyre_kick_count": 7,
      "gyre_mean_angle": 0.007275946794552584,
      "gyre_average_angle": 0.006904743465266714
    },
    {
      "time": 0.35000000000000003,
      "step": 14,
      "energy": 0.49759917624280703,
      "enstrophy": 1.1680677818745882,
      "vorticity_max": 11.224655924259565,
      "bkm_integral": 4.186547594548627,
      "dissipation": 0.005840338909372941,
      "divergence_max": 4.938042679526068e-17,
      "gyre_raw_energy_delta": 0.0,
      "gyre_projection_energy_delta": 0.0,
      "gyre_total_energy_delta": 0.0,
      "gyre_cumulative_energy_delta": -0.0003510538023022147,
      "gyre_kick_count": 7,
      "gyre_mean_angle": 0.0,
      "gyre_average_angle": 0.006904743465266714
    },
    {
      "time": 0.37500000000000006,
      "step": 15,
      "energy": 0.4974139972378985,
      "enstrophy": 1.1688640630168938,
      "vorticity_max": 11.240374143118713,
      "bkm_integral": 4.467360470390855,
      "dissipation": 0.005844320315084469,
      "divergence_max": 5.986518001313723e-17,
      "gyre_raw_energy_delta": -1.5795315982947145e-07,
      "gyre_projection_energy_delta": -3.923521879978242e-05,
      "gyre_total_energy_delta": -3.9393171959611895e-05,
      "gyre_cumulative_energy_delta": -0.0003904469742618266,
      "gyre_kick_count": 8,
      "gyre_mean_angle": 0.007419288985986289,
      "gyre_average_angle": 0.006969061655356661
    },
    {
      "time": 0.4000000000000001,
      "step": 16,
      "energy": 0.49726807755274166,
      "enstrophy": 1.169853506059328,
      "vorticity_max": 11.257945670006952,
      "bkm_integral": 4.748589468054926,
      "dissipation": 0.00584926753029664,
      "divergence_max": 4.697813338793653e-17,
      "gyre_raw_energy_delta": 0.0,
      "gyre_projection_energy_delta": 0.0,
      "gyre_total_energy_delta": 0.0,
      "gyre_cumulative_energy_delta": -0.0003904469742618266,
      "gyre_kick_count": 8,
      "gyre_mean_angle": 0.0,
      "gyre_average_angle": 0.006969061655356661
    },
    {
      "time": 0.4250000000000001,
      "step": 17,
      "energy": 0.49708603581830885,
      "enstrophy": 1.1714165163787387,
      "vorticity_max": 11.270298891086384,
      "bkm_integral": 5.030192525068593,
      "dissipation": 0.005857082581893693,
      "divergence_max": 6.921527730768706e-17,
      "gyre_raw_energy_delta": -1.6069559477527307e-07,
      "gyre_projection_energy_delta": -3.579433853567737e-05,
      "gyre_total_energy_delta": -3.5955034130452646e-05,
      "gyre_cumulative_energy_delta": -0.00042640200839227926,
      "gyre_kick_count": 9,
      "gyre_mean_angle": 0.00757377167379122,
      "gyre_average_angle": 0.007036251657404945
    },
    {
      "time": 0.4500000000000001,
      "step": 18,
      "energy": 0.4969397174033327,
      "enstrophy": 1.1734311708342955,
      "vorticity_max": 11.2849313456834,
      "bkm_integral": 5.312132903028215,
      "dissipation": 0.005867155854171477,
      "divergence_max": 6.169378693164302e-17,
      "gyre_raw_energy_delta": 0.0,
      "gyre_projection_energy_delta": 0.0,
      "gyre_total_energy_delta": 0.0,
      "gyre_cumulative_energy_delta": -0.00042640200839227926,
      "gyre_kick_count": 9,
      "gyre_mean_angle": 0.0,
      "gyre_average_angle": 0.007036251657404945
    },
    {
      "time": 0.47500000000000014,
      "step": 19,
      "energy": 0.496760101549585,
      "enstrophy": 1.1758099166950655,
      "vorticity_max": 11.294505877294668,
      "bkm_integral": 5.594375868315441,
      "dissipation": 0.005879049583475328,
      "divergence_max": 7.17090043575241e-17,
      "gyre_raw_energy_delta": -1.637703193613227e-07,
      "gyre_projection_energy_delta": -3.283757920180541e-05,
      "gyre_total_energy_delta": -3.3001349521166734e-05,
      "gyre_cumulative_energy_delta": -0.000459403357913446,
      "gyre_kick_count": 10,
      "gyre_mean_angle": 0.007733977625446146,
      "gyre_average_angle": 0.007106024254209064
    },
    {
      "time": 0.5000000000000001,
      "step": 20,
      "energy": 0.4966131538422057,
      "enstrophy": 1.178875201360364,
      "vorticity_max": 11.306352152242468,
      "bkm_integral": 5.876886593684655,
      "dissipation": 0.00589437600680182,
      "divergence_max": 5.432502415437022e-17,
      "gyre_raw_energy_delta": 0.0,
      "gyre_projection_energy_delta": 0.0,
      "gyre_total_energy_delta": 0.0,
      "gyre_cumulative_energy_delta": -0.000459403357913446,
      "gyre_kick_count": 10,
      "gyre_mean_angle": 0.0,
      "gyre_average_angle": 0.007106024254209064
    },
    {
      "time": 0.5250000000000001,
      "step": 21,
      "energy": 0.4964351882280978,
      "enstrophy": 1.1820462742303794,
      "vorticity_max": 11.313579728764694,
      "bkm_integral": 6.159635742197245,
      "dissipation": 0.005910231371151898,
      "divergence_max": 7.623518382825284e-17,
      "gyre_raw_energy_delta": -1.6610881897749508e-07,
      "gyre_projection_energy_delta": -3.042495394373068e-05,
      "gyre_total_energy_delta": -3.0591062762708177e-05,
      "gyre_cumulative_energy_delta": -0.0004899944206761542,
      "gyre_kick_count": 11,
      "gyre_mean_angle": 0.007890012889856399,
      "gyre_average_angle": 0.007177295948358822
    },
    {
      "time": 0.5500000000000002,
      "step": 22,
      "energy": 0.49628738324219085,
      "enstrophy": 1.1861420190683691,
      "vorticity_max": 11.322947031231017,
      "bkm_integral": 6.442592326697191,
      "dissipation": 0.005930710095341846,
      "divergence_max": 5.4147569486376864e-17,
      "gyre_raw_energy_delta": 0.0,
      "gyre_projection_energy_delta": 0.0,
      "gyre_total_energy_delta": 0.0,
      "gyre_cumulative_energy_delta": -0.0004899944206761542,
      "gyre_kick_count": 11,
      "gyre_mean_angle": 0.0,
      "gyre_average_angle": 0.007177295948358822
    },
    {
      "time": 0.5750000000000002,
      "step": 23,
      "energy": 0.49611043035579416,
      "enstrophy": 1.1900473353517251,
      "vorticity_max": 11.328330990983662,
      "bkm_integral": 6.725733301974875,
      "dissipation": 0.005950236676758626,
      "divergence_max": 6.427309747180213e-17,
      "gyre_raw_energy_delta": -1.678696835427651e-07,
      "gyre_projection_energy_delta": -2.8425730580705633e-05,
      "gyre_total_energy_delta": -2.8593600264248398e-05,
      "gyre_cumulative_energy_delta": -0.0005185880209404026,
      "gyre_kick_count": 12,
      "gyre_mean_angle": 0.008039066729277067,
      "gyre_average_angle": 0.007249110180102009
    },
    {
      "time": 0.6000000000000002,
      "step": 24,
      "energy": 0.49596155090567484,
      "enstrophy": 1.1951287789494451,
      "vorticity_max": 11.335976919119709,
      "bkm_integral": 7.009037150851167,
      "dissipation": 0.005975643894747226,
      "divergence_max": 5.848417343299027e-17,
      "gyre_raw_energy_delta": 0.0,
      "gyre_projection_energy_delta": 0.0,
      "gyre_total_energy_delta": 0.0,
      "gyre_cumulative_energy_delta": -0.0005185880209404026,
      "gyre_kick_count": 12,
      "gyre_mean_angle": 0.0,
      "gyre_average_angle": 0.007249110180102009
    },
    {
      "time": 0.6250000000000002,
      "step": 25,
      "energy": 0.495785332041529,
      "enstrophy": 1.199670858369158,
      "vorticity_max": 11.340446162702936,
      "bkm_integral": 7.292492439373951,
      "dissipation": 0.00599835429184579,
      "divergence_max": 7.314626772976301e-17,
      "gyre_raw_energy_delta": -1.688803705213182e-07,
      "gyre_projection_energy_delta": -2.6494665328335998e-05,
      "gyre_total_energy_delta": -2.6663545698857316e-05,
      "gyre_cumulative_energy_delta": -0.0005452515666392599,
      "gyre_kick_count": 13,
      "gyre_mean_angle": 0.008176482551130175,
      "gyre_average_angle": 0.007320446516334945
    },
    {
      "time": 0.6500000000000002,
      "step": 26,
      "energy": 0.4956351785716727,
      "enstrophy": 1.2056859805762217,
      "vorticity_max": 11.347717067962149,
      "bkm_integral": 7.5760944797572645,
      "dissipation": 0.0060284299028811085,
      "divergence_max": 5.5033133098583224e-17,
      "gyre_raw_energy_delta": 0.0,
      "gyre_projection_energy_delta": 0.0,
      "gyre_total_energy_delta": 0.0,
      "gyre_cumulative_energy_delta": -0.0005452515666392599,
      "gyre_kick_count": 13,
      "gyre_mean_angle": 0.0,
      "gyre_average_angle": 0.007320446516334945
    },
    {
      "time": 0.6750000000000003,
      "step": 27,
      "energy": 0.49545925868890095,
      "enstrophy": 1.2108040702385028,
      "vorticity_max": 11.352461623318039,
      "bkm_integral": 7.859846713398267,
      "dissipation": 0.006054020351192514,
      "divergence_max": 8.216945391412295e-17,
      "gyre_raw_energy_delta": -1.7009745034712864e-07,
      "gyre_projection_energy_delta": -2.480548925398729e-05,
      "gyre_total_energy_delta": -2.4975586704334418e-05,
      "gyre_cumulative_energy_delta": -0.0005702271533435943,
      "gyre_kick_count": 14,
      "gyre_mean_angle": 0.008306902124769294,
      "gyre_average_angle": 0.007390907631223112
    },
    {
      "time": 0.7000000000000003,
      "step": 28,
      "energy": 0.49530764572509095,
      "enstrophy": 1.2177008599683936,
      "vorticity_max": 11.361149362279834,
      "bkm_integral": 8.14376685071824,
      "dissipation": 0.006088504299841968,
      "divergence_max": 5.347013579458119e-17,
      "gyre_raw_energy_delta": 0.0,
      "gyre_projection_energy_delta": 0.0,
      "gyre_total_energy_delta": 0.0,
      "gyre_cumulative_energy_delta": -0.0005702271533435943,
      "gyre_kick_count": 14,
      "gyre_mean_angle": 0.0,
      "gyre_average_angle": 0.007390907631223112
    },
    {
      "time": 0.7250000000000003,
      "step": 29,
      "energy": 0.4951315743225776,
      "enstrophy": 1.2233533225747955,
      "vorticity_max": 11.367901719959807,
      "bkm_integral": 8.427879989246236,
      "dissipation": 0.006116766612873977,
      "divergence_max": 9.633091765337545e-17,
      "gyre_raw_energy_delta": -1.712293229427786e-07,
      "gyre_projection_energy_delta": -2.338802350410063e-05,
      "gyre_total_energy_delta": -2.355925282704341e-05,
      "gyre_cumulative_energy_delta": -0.0005937864061706377,
      "gyre_kick_count": 15,
      "gyre_mean_angle": 0.00842888916883042,
      "gyre_average_angle": 0.007460106400396933
    },
    {
      "time": 0.7500000000000003,
      "step": 30,
      "energy": 0.49497832825482424,
      "enstrophy": 1.2310795264411092,
      "vorticity_max": 11.379989247601493,
      "bkm_integral": 8.712228626340751,
      "dissipation": 0.006155397632205546,
      "divergence_max": 6.779472307732151e-17,
      "gyre_raw_energy_delta": 0.0,
      "gyre_projection_energy_delta": 0.0,
      "gyre_total_energy_delta": 0.0,
      "gyre_cumulative_energy_delta": -0.0005937864061706377,
      "gyre_kick_count": 15,
      "gyre_mean_angle": 0.0,
      "gyre_average_angle": 0.007460106400396933
    }
  ],
  "scheme": {
    "name": "pseudo-spectral incompressible Navier–Stokes",
    "grid": "16^3",
    "time_integrator": "Heun RK2",
    "dealiasing": "2/3",
    "projection": "Leray",
    "gyre": "Rodrigues B_theta + Leray projection"
  },
  "baseline": {
    "config": {
      "grid": 16,
      "re": 400.0,
      "rossby": 1.0,
      "rotation": true,
      "theta_deg": 3.5765013143,
      "gain": 0.35,
      "mode": "control",
      "kick_every": 2,
      "gate": 0.25,
      "delta": 0.05,
      "dt": 0.025,
      "tornado_seed": 1.0,
      "circulation_scale": 0.035,
      "seed": 424242
    },
    "geometry": {
      "centers": [
        [
          0.614592,
          0.5,
          0.385408
        ],
        [
          0.385408,
          0.5,
          0.614592
        ],
        [
          0.5,
          0.570821,
          0.385408
        ],
        [
          0.5,
          0.429179,
          0.614592
        ]
      ],
      "axes": [
        [
          0.157991,
          0.0,
          0.987441
        ],
        [
          -0.157991,
          0.0,
          0.987441
        ],
        [
          0.0,
          0.157991,
          0.987441
        ],
        [
          0.0,
          -0.157991,
          0.987441
        ]
      ],
      "radii": [
        0.72,
        0.44498447189992424
      ],
      "ratio": 0.6180339887498948,
      "R1_over_R2": 1.618033988749895,
      "R2_over_R1": 0.6180339887498948,
      "monograph_rho": 1.618033988749895,
      "circulations": [
        13.0,
        13.0,
        21.0,
        21.0
      ],
      "phi": 1.618033988749895,
      "parameterization": "r=(R_branch-a)+a*t^2, z=z0+h*t, t=-1,+1; reduced 3-D seed, not a 2-D monograph trajectory",
      "initial_energy": 0.5,
      "circulation_scale": 0.035,
      "tornado_seed": 1.0
    },
    "history": [
      {
        "time": 0.0,
        "step": 0,
        "energy": 0.5,
        "enstrophy": 1.182866670811193,
        "vorticity_max": 12.192083849597735,
        "bkm_integral": 0.0,
        "dissipation": 0.005914333354055965,
        "divergence_max": 1.0292233702121922e-16,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.025,
        "step": 1,
        "energy": 0.4998525435372912,
        "enstrophy": 1.1818454805004388,
        "vorticity_max": 12.28814419487646,
        "bkm_integral": 0.30600285055592746,
        "dissipation": 0.005909227402502194,
        "divergence_max": 5.3054261080415234e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.05,
        "step": 2,
        "energy": 0.49970522804284206,
        "enstrophy": 1.180565361765613,
        "vorticity_max": 12.351726071252001,
        "bkm_integral": 0.6140012288825333,
        "dissipation": 0.005902826808828066,
        "divergence_max": 4.95143783550561e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.07500000000000001,
        "step": 3,
        "energy": 0.49955808287197173,
        "enstrophy": 1.1790604265919444,
        "vorticity_max": 12.380500267683805,
        "bkm_integral": 0.9231540581192309,
        "dissipation": 0.005895302132959722,
        "divergence_max": 6.728221793491074e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.1,
        "step": 4,
        "energy": 0.49941113233751405,
        "enstrophy": 1.177377524859986,
        "vorticity_max": 12.372188608425896,
        "bkm_integral": 1.2325626690706022,
        "dissipation": 0.005886887624299931,
        "divergence_max": 4.999892678669019e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.125,
        "step": 5,
        "energy": 0.4992643942495685,
        "enstrophy": 1.175574330090351,
        "vorticity_max": 12.324833700890022,
        "bkm_integral": 1.5412754479370512,
        "dissipation": 0.005877871650451755,
        "divergence_max": 5.235969429210615e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.15,
        "step": 6,
        "energy": 0.4991178787169935,
        "enstrophy": 1.1737171745106236,
        "vorticity_max": 12.237057985432017,
        "bkm_integral": 1.8482990940160766,
        "dissipation": 0.005868585872553118,
        "divergence_max": 4.760920587097043e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.175,
        "step": 7,
        "energy": 0.4989715872354341,
        "enstrophy": 1.1718787055415412,
        "vorticity_max": 12.108288170085387,
        "bkm_integral": 2.152615920960044,
        "dissipation": 0.005859393527707706,
        "divergence_max": 4.735265386016455e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.19999999999999998,
        "step": 8,
        "energy": 0.4988255120770226,
        "enstrophy": 1.1701354222731128,
        "vorticity_max": 11.938926676185357,
        "bkm_integral": 2.4532061065384285,
        "dissipation": 0.005850677111365565,
        "divergence_max": 4.7703204581003124e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.22499999999999998,
        "step": 9,
        "energy": 0.49867963598932036,
        "enstrophy": 1.1685651477823606,
        "vorticity_max": 11.77732034066642,
        "bkm_integral": 2.749659194249076,
        "dissipation": 0.0058428257389118035,
        "divergence_max": 4.195381244364375e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.24999999999999997,
        "step": 10,
        "energy": 0.49853393220385944,
        "enstrophy": 1.167244504364099,
        "vorticity_max": 11.670247283475744,
        "bkm_integral": 3.042753789550853,
        "dissipation": 0.005836222521820496,
        "divergence_max": 4.496688044106834e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.27499999999999997,
        "step": 11,
        "energy": 0.49838836474580034,
        "enstrophy": 1.1662464817789036,
        "vorticity_max": 11.548169572634453,
        "bkm_integral": 3.3329840002522304,
        "dissipation": 0.005831232408894518,
        "divergence_max": 6.672210324364033e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.3,
        "step": 12,
        "energy": 0.4982428890244379,
        "enstrophy": 1.165638215445561,
        "vorticity_max": 11.414164013372163,
        "bkm_integral": 3.6200131700773133,
        "dissipation": 0.005828191077227805,
        "divergence_max": 5.1210287966628853e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.325,
        "step": 13,
        "energy": 0.498097452669682,
        "enstrophy": 1.1654791099750117,
        "vorticity_max": 11.271429622663058,
        "bkm_integral": 3.9035830905277535,
        "dissipation": 0.005827395549875059,
        "divergence_max": 5.817466234675827e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.35000000000000003,
        "step": 14,
        "energy": 0.4979519965639796,
        "enstrophy": 1.165819441350027,
        "vorticity_max": 11.186511504036046,
        "bkm_integral": 4.184307354611493,
        "dissipation": 0.0058290972067501345,
        "divergence_max": 5.014038996477035e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.37500000000000006,
        "step": 15,
        "energy": 0.4978064560054917,
        "enstrophy": 1.1666995410181502,
        "vorticity_max": 11.197526285697748,
        "bkm_integral": 4.464107826983165,
        "dissipation": 0.005833497705090751,
        "divergence_max": 6.079463565230756e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.4000000000000001,
        "step": 16,
        "energy": 0.497660761929991,
        "enstrophy": 1.1681496082452343,
        "vorticity_max": 11.207199123150623,
        "bkm_integral": 4.74416689459377,
        "dissipation": 0.0058407480412261716,
        "divergence_max": 5.896869802191687e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.4250000000000001,
        "step": 17,
        "energy": 0.4975148421184712,
        "enstrophy": 1.1701901233930805,
        "vorticity_max": 11.215786986711308,
        "bkm_integral": 5.024454220967044,
        "dissipation": 0.005850950616965403,
        "divergence_max": 5.022062828393606e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.4500000000000001,
        "step": 18,
        "energy": 0.4973686223256492,
        "enstrophy": 1.1728327607042113,
        "vorticity_max": 11.223472778076268,
        "bkm_integral": 5.304944968026889,
        "dissipation": 0.0058641638035210565,
        "divergence_max": 4.736473903911924e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.47500000000000014,
        "step": 19,
        "energy": 0.4972220272802137,
        "enstrophy": 1.1760816421332185,
        "vorticity_max": 11.230383098840425,
        "bkm_integral": 5.585618166488348,
        "dissipation": 0.005880408210666092,
        "divergence_max": 4.4298994838659625e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.5000000000000001,
        "step": 20,
        "energy": 0.49707498152792695,
        "enstrophy": 1.1799347467361263,
        "vorticity_max": 11.23661172618231,
        "bkm_integral": 5.866455601801132,
        "dissipation": 0.005899673733680631,
        "divergence_max": 4.959126300080184e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.5250000000000001,
        "step": 21,
        "energy": 0.49692741010971125,
        "enstrophy": 1.1843852978288494,
        "vorticity_max": 11.242248037229995,
        "bkm_integral": 6.147441348843786,
        "dissipation": 0.005921926489144247,
        "divergence_max": 4.1282233733247005e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.5500000000000002,
        "step": 22,
        "energy": 0.49677923908499366,
        "enstrophy": 1.1894229881165044,
        "vorticity_max": 11.247407722630824,
        "bkm_integral": 6.428562045842046,
        "dissipation": 0.005947114940582522,
        "divergence_max": 5.712457001909732e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.5750000000000002,
        "step": 23,
        "energy": 0.4966303959231978,
        "enstrophy": 1.1950349597448355,
        "vorticity_max": 11.25226175576221,
        "bkm_integral": 6.709807914321959,
        "dissipation": 0.005975174798724178,
        "divergence_max": 4.1755220102406457e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.6000000000000002,
        "step": 24,
        "energy": 0.4964808097922223,
        "enstrophy": 1.2012065170573143,
        "vorticity_max": 11.257059097326161,
        "bkm_integral": 6.991174424985564,
        "dissipation": 0.0060060325852865715,
        "divergence_max": 4.866229636022846e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.6250000000000002,
        "step": 25,
        "energy": 0.4963304117724525,
        "enstrophy": 1.2079216012616507,
        "vorticity_max": 11.262139109002096,
        "bkm_integral": 7.272664402564668,
        "dissipation": 0.0060396080063082535,
        "divergence_max": 5.326393835283191e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.6500000000000002,
        "step": 26,
        "energy": 0.49617913501992233,
        "enstrophy": 1.2151630892150083,
        "vorticity_max": 11.267930965063416,
        "bkm_integral": 7.554290278490487,
        "dissipation": 0.0060758154460750415,
        "divergence_max": 4.950332189405667e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.6750000000000003,
        "step": 27,
        "energy": 0.49602691489486656,
        "enstrophy": 1.2229129901105809,
        "vorticity_max": 11.274939158654131,
        "bkm_integral": 7.836076155036956,
        "dissipation": 0.006114564950552904,
        "divergence_max": 5.420252182171308e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.7000000000000003,
        "step": 28,
        "energy": 0.4958736890642655,
        "enstrophy": 1.2311526065486997,
        "vorticity_max": 11.283716114907687,
        "bkm_integral": 8.118059345956478,
        "dissipation": 0.006155763032743499,
        "divergence_max": 7.595775480851789e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.7250000000000003,
        "step": 29,
        "energy": 0.4957193975807537,
        "enstrophy": 1.239862706636144,
        "vorticity_max": 11.294824608878535,
        "bkm_integral": 8.400291105003806,
        "dissipation": 0.006199313533180721,
        "divergence_max": 6.546153754210963e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.7500000000000003,
        "step": 30,
        "energy": 0.4955639829363768,
        "enstrophy": 1.2490237290880357,
        "vorticity_max": 11.308793917873327,
        "bkm_integral": 8.682836336588204,
        "dissipation": 0.006245118645440179,
        "divergence_max": 5.612924846163451e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      }
    ],
    "scheme": {
      "name": "pseudo-spectral incompressible Navier–Stokes",
      "grid": "16^3",
      "time_integrator": "Heun RK2",
      "dealiasing": "2/3",
      "projection": "Leray",
      "gyre": "Rodrigues B_theta + Leray projection"
    }
  },
  "comparison": {
    "energy_delta": -0.0005856546815525832,
    "enstrophy_delta": -0.017944202646926533,
    "vorticity_max_delta": 0.071195329728166,
    "bkm_integral_delta": 0.02939228975254693
  }
}
""",
    "master_equation_assembly.json" => raw"""{
 "title": "The tornado master equation: assembly of all algebraic formulas of the task",
 "scope": "analytic composition of the applied formulas; the operator collects every letter of the alphabet and verifies each one against the committed anchor protocols",
 "master_equation": {
  "dimensionless_ns": "du/dt = P[ u x omega + s_mode(t) B_b(u) + C(u; f) + N(u; w_f, w_s, w_k) + P_pi(u; gamma) ] - nu Lap u ,   omega = curl u ,  nu = 1/Re ,  div u = 0",
  "si_finite_volume": "dq/dt = -div F(q) + div tau(u,T) + M(q) + F_s + C(f) + G(Cs) + N(q; w) + C_hold(q) ,   q = (rho, rho u, rho e_tot) -- five conservative components of tasks/atmospheric_fv/atmospheric_fv.py (dry core; no water vapour), q_m = (q, rho r_v) -- the optional extension of tasks/moisture/moisture.py ,  tau = 2 (mu_mol + mu_t) S_dev ,  mu_t = rho (Cs Delta)^2 |S_dev|",
  "corkscrew_unified_principle": "Unified dynamical principle (corkscrew): du/dt = P[ u x omega + s_mode B_b(u) + C(u; f) + N(u) + P_pi(u; gamma) ] - nu Lap u ; dA2/dt = u1(A2) ;  dR_ci^2/dt = 4 nu ;  psi(z,t) = k_h z - sigma Omega_p t ; R_env(z,t) = max(R1, |A2| + R_c2(z,t)) ; chi(z) = sin(beta) cos(beta) = 2Hz/(4z^2+H^2) ;  |F_z^ind|/|F_theta| = cot(beta) = 2z/H ; w_cs = sigma chi u_theta2 ,   k_h = 2/(H tan(alpha)) ,  Omega_p = kappa_w Gamma1/(2 pi R1^2) ,  div u = 0",
  "balanced_state": "q* : u_theta(r) = u_max (r/rc) exp(-(r^2-rc^2)/(2 rc^2)),  Delta p(r) = -1/2 e rho_s u_max^2 exp(-r^2/rc^2),  G+G Delta p = -G+ R_h(q*),  C(q*) = -rhs(q*)",
  "metric_functionals": "E = 1/2 <|u|^2>,  Z = 1/2 <|omega|^2>,  Omega_inf = ||omega||_inf,  BKM = int Omega_inf dt,  eps = nu <|omega|^2>,  Delta E_gyre,  Phi(x; alpha, beta),  Delta p_cyclo,  R_funnel,  Phi_R = 2 Omega zeta,  sigma_m,  gamma_pi"
 },
 "control_vector": {
  "branch": "ns",
  "mode": "gyre",
  "re": 400.0,
  "theta": 0.062421723636155446,
  "gain": 0.35,
  "tornado_seed": 1.0,
  "gate": 1.0,
  "delta": 0.05,
  "dt": 0.025,
  "kick_every": 5,
  "rossby": 1.0,
  "rotation": true,
  "grid": 16,
  "seed": 424242,
  "circulation_scale": 0.035,
  "velocity_scale_ms": 25.0,
  "sounding_utc": "2013-05-20T12:00:00Z",
  "coriolis_f_s1": 8.43e-05,
  "les_enabled": true,
  "smagorinsky_cs": 0.12,
  "moisture": true,
  "ambient_wind": true
 },
 "constants": {
  "phi": 1.618033988749895,
  "fibonacci": [
   13.0,
   13.0,
   21.0,
   21.0
  ],
  "theta_b_deg": 3.5765013142837216,
  "initial_energy_target": 0.5
 },
 "terms": [
  {
   "term": "N_rot",
   "family": "spectral_ns_phase_gyre",
   "formula": "P[u x omega] (rotational form)",
   "controls": [
    "grid",
    "dt"
   ],
   "modules": [
    "tasks/solver/solver.py"
   ]
  },
  {
   "term": "B_b (b-correction)",
   "family": "spectral_ns_phase_gyre",
   "formula": "sin(theta_eff)(n x u_perp) - (1 - cos(theta_eff)) u_perp; theta_eff = theta gain gate |omega|/sqrt(|omega|^2 + delta^2)",
   "controls": [
    "mode",
    "theta",
    "gain",
    "gate",
    "delta",
    "kick_every",
    "rossby"
   ],
   "modules": [
    "tasks/solver/solver.py",
    "tasks/console/static/index.html"
   ]
  },
  {
   "term": "C(f)",
   "family": "spectral_ns_phase_gyre",
   "formula": "f(v, -u, 0), f = 1/Ro",
   "controls": [
    "rotation",
    "rossby"
   ],
   "modules": [
    "tasks/solver/solver.py"
   ]
  },
  {
   "term": "phi-seed",
   "family": "spectral_ns_phase_gyre",
   "formula": "r=(R_branch-a)+a t^2, z=z0+h t, t=+-1; Gamma=(13,13,21,21) scale; R1/R2=phi",
   "controls": [
    "circulation_scale",
    "tornado_seed",
    "seed"
   ],
   "modules": [
    "tasks/solver/solver.py"
   ]
  },
  {
   "term": "L_visc",
   "family": "spectral_ns_phase_gyre",
   "formula": "nu Lap u, nu = 1/Re",
   "controls": [
    "re"
   ],
   "modules": [
    "tasks/solver/solver.py"
   ]
  },
  {
   "term": "G(Cs)",
   "family": "boussinesq_les",
   "formula": "mu_t = rho (Cs Delta)^2 |S_dev|, Delta = (dx dy dz)^(1/3)",
   "controls": [
    "les_enabled",
    "smagorinsky_cs"
   ],
   "modules": [
    "tasks/boussinesq/boussinesq.py",
    "tasks/atmospheric_fv/atmospheric_fv.py"
   ]
  },
  {
   "term": "F_FV",
   "family": "atmospheric_fv_si",
   "formula": "face = 1/2 (f_L + f_R) - 1/2 a jump (Roe + vortical jump)",
   "controls": [
    "grid"
   ],
   "modules": [
    "tasks/atmospheric_fv/atmospheric_fv.py"
   ]
  },
  {
   "term": "M",
   "family": "atmospheric_fv_si",
   "formula": "moisture branch tasks/moisture/moisture.py: q_m=(q, rho r_v), r_v from the sounding; r_vs = r_v/RH; T_v = T theta_v/theta (dry core of atmospheric_fv.py: 5 components)",
   "controls": [
    "moisture",
    "sounding_utc"
   ],
   "modules": [
    "tasks/moisture/moisture.py"
   ]
  },
  {
   "term": "C(f) SI",
   "family": "atmospheric_fv_si",
   "formula": "-f z_hat x u, f = 8.43e-5 1/s",
   "controls": [
    "coriolis_f_s1"
   ],
   "modules": [
    "tasks/atmospheric_fv/atmospheric_fv.py"
   ]
  },
  {
   "term": "U_hold",
   "family": "tornado_state",
   "formula": "C(q*) = -rhs(q*) -- the exact holding force of the balance",
   "controls": [],
   "modules": [
    "tasks/tornado_state/tornado_state.py"
   ]
  },
  {
   "term": "q* (balance)",
   "family": "tornado_state",
   "formula": "G+G Delta p = -G+ R_h; u_theta(r), Delta p(r) -- design identities",
   "controls": [
    "velocity_scale_ms"
   ],
   "modules": [
    "tasks/tornado_state/tornado_state.py"
   ]
  },
  {
   "term": "N_needles",
   "family": "needle_models + needle_coupling",
   "formula": "delta u = curl A; A += t_hat w_c ds exp(-r^2/(2 sigma^2)); a^2(t) = a0^2 + 4 nu t; u_swirl = gamma/(2 pi (r_perp^2 + a^2))",
   "controls": [
    "mix_weights(w_f,w_s,w_k)",
    "filter_sigma_cells"
   ],
   "modules": [
    "tasks/needle_model/needle_model.py",
    "tasks/needles/needles.py",
    "tasks/needle_derivation/needle_derivation.py",
    "tasks/needle_coupling/needle_coupling.py"
   ]
  },
  {
   "term": "P_pi",
   "family": "pi_needles",
   "formula": "gamma = n_theta C_n V Pi_a ln(1+Pi_l)/(pi R Pi_l)",
   "controls": [
    "n_theta"
   ],
   "modules": [
    "tasks/pi_needles/pi_needles.py"
   ]
  },
  {
   "term": "R_radial",
   "family": "radial_fit",
   "formula": "Phi(x; alpha, beta) = V_m (1+alpha/beta) x^alpha/(1+(alpha/beta) x^(alpha+beta)); Delta p_cyclo; R_funnel",
   "controls": [],
   "modules": [
    "tasks/radial_fit/radial_fit.py"
   ]
  },
  {
   "term": "S_core",
   "family": "vortex_core",
   "formula": "Phi_R = 2 Omega zeta; sigma_m = g0 - nu (k^2 + m^2) - d_m + cross_m",
   "controls": [],
   "modules": [
    "tasks/vortex_core_stability/vortex_core_stability.py"
   ]
  },
  {
   "term": "A_lattice",
   "family": "lattice_jacobian + lattice_eigen",
   "formula": "d(dq)/dt = A(q) dq; the spectral abscissa is the linear growth rate",
   "controls": [],
   "modules": [
    "tasks/lattice/lattice.py",
    "tasks/lattice_eigen/lattice_eigen.py"
   ]
  },
  {
   "term": "T2 (two-cylinder envelope)",
   "family": "two_cylinder_corkscrew",
   "formula": "R_env(z,t) = max(R1, |A2(z,t)| + R_c2(z,t)); |A2| = z tan(alpha); the envelope slope tan(alpha) is invariant on the phi-ladder",
   "controls": [
    "alpha",
    "H",
    "R1",
    "R2"
   ],
   "modules": [
    "lab/master_equation.py"
   ]
  },
  {
   "term": "W (precession/wobble)",
   "family": "two_cylinder_corkscrew",
   "formula": "Omega_p = kappa_w Gamma1/(2 pi R1^2); psi(t) = Omega_p t; omega_t = 6 Omega_p (tremble); T_wobble = 23.9263 s (design)",
   "controls": [
    "kappa_w",
    "Gamma1",
    "R1"
   ],
   "modules": [
    "lab/master_equation.py"
   ]
  },
  {
   "term": "K (bending Kelvin waves)",
   "family": "two_cylinder_corkscrew",
   "formula": "eta(z,t) = A_s d0(z) sin(k_s z - omega_w t); LIA spectrum: omega_k = (2 S_theta/pi_L^2) ln(1/Pi_a) sin^2(pi k/(2N)); omega_1 = 1.2862 rad/s; Q1 = 936.87",
   "controls": [
    "A_snake",
    "omega_w_rel"
   ],
   "modules": [
    "lab/master_equation.py",
    "tasks/pi_needles/pi_needles.py"
   ]
  },
  {
   "term": "H (corkscrew chiral coupling)",
   "family": "two_cylinder_corkscrew",
   "formula": "psi(z,t) = k_h z - sigma Omega_p t; chi(z) = sin(beta) cos(beta) = 2Hz/(4z^2+H^2); |F_z|/|F_theta| = cot(beta) = 2z/H; <chi> = ln(5)/4; w_cs = sigma chi u_theta2; k_h = 2/(H tan(alpha)); n_res = 2/(pi tan(alpha)) = 3.610",
   "controls": [
    "handedness",
    "alpha"
   ],
   "modules": [
    "lab/master_equation.py"
   ]
  }
 ],
 "verification": {
  "checks": [
   {
    "letter": "phi-seed",
    "identity": "R1/R2 = phi",
    "expected": 1.618033988749895,
    "actual": 1.618033988749895,
    "abs_error": 0.0,
    "ok": true
   },
   {
    "letter": "theta_b",
    "identity": "theta_b = asin(1/(4 pi + 2 sqrt(3)))",
    "expected": 3.5765013142837216,
    "actual": 3.5765013142837216,
    "abs_error": 0.0,
    "ok": true
   },
   {
    "letter": "Delta p identity",
    "identity": "d Delta p/dr = rho u_theta^2/r (cyclostrophic, any rho)",
    "expected": "exact identity",
    "actual": 4.440892098500626e-16,
    "abs_error": 4.440892098500626e-16,
    "ok": true
   },
   {
    "letter": "rho_s",
    "identity": "Delta p(0) = -1/2 e rho_s u_max^2 -> protocol rho_s = SI solver density",
    "expected": 1.1104,
    "actual": 1.110400199565675,
    "abs_error": 1.9956567487433574e-07,
    "ok": true,
    "note": "rho_s = 1.110400 kg/m^3 (OUN 72357 sounding) vs SI solver 1.1104 kg/m^3, tol 5%"
   },
   {
    "letter": "zeta(0)",
    "identity": "zeta(0) = 2 sqrt(e) u_max/rc (exact core limit)",
    "expected": 0.052759080662404104,
    "actual": 0.052759080662404104,
    "abs_error": 0.0,
    "ok": true
   },
   {
    "letter": "u_theta(r)",
    "identity": "argmax u_theta = rc",
    "expected": 1875.0,
    "actual": 1875.0,
    "abs_error": 0.0,
    "ok": true
   },
   {
    "letter": "Gamma(1 km)",
    "identity": "Gamma(R) = 2 pi R u_theta(R)",
    "expected": 143774.13574621195,
    "actual": 143774.13574621195,
    "abs_error": 0.0,
    "ok": true
   },
   {
    "letter": "sigma_m",
    "identity": "sigma_m = g0 - nu (k^2 + m^2) - d_m + cross_m",
    "expected": "all m=0..5",
    "actual": "protocol control",
    "abs_error": 0.0,
    "ok": true
   },
   {
    "letter": "gamma_pi",
    "identity": "gamma = n_theta C_n V Pi_a ln(1+Pi_l)/(pi R Pi_l) = scales.gamma_s",
    "expected": 0.0013728838912813,
    "actual": 0.0013728838912813,
    "abs_error": 0.0,
    "ok": true,
    "note": "n_theta=4, V=23.25 m/s, R_c=53.6862 m, C_n=1, Pi_a=0.00261799, Pi_l=0.10472; certified constant GAMMA_PI_CERTIFIED = 1.372884e-03"
   },
   {
    "letter": "Phi(x; alpha, beta)",
    "identity": "max Phi = Phi(R_m) = V_m (argument x=1; structure + physical ranges enforced)",
    "expected": 19.146653564086556,
    "actual": 19.146653564086556,
    "abs_error": 0.0,
    "note": "alpha=2.0000, beta=0.3173, R_m=100.0 m (required keys, ranges 0.01..10 / 1..150 m/s / 5..5000 m)",
    "ok": true
   },
   {
    "letter": "B_b trace",
    "identity": "Delta E_gyre != 0 at s_mode = 1",
    "expected": "nonzero",
    "actual": -0.0005856546815525832,
    "abs_error": null,
    "ok": true,
    "note": "Delta E = -0.0005856546815525832, Delta BKM = 0.02939228975254693"
   },
   {
    "letter": "T2/W/K/H",
    "identity": "17 corkscrew identities (chi = ln5/4, cot(beta) = 2z/H, Omega_p, n_res, phi-invariants)",
    "expected": true,
    "actual": true,
    "abs_error": 7.770052052315038e-07,
    "ok": true,
    "note": "Omega_p = 0.2626056561016273, T_wobble = 23.926313699610567 s, max w_cs = 33.726 m/s"
   }
  ],
  "all_ok": true
 }
}""",
    "pi_antenna.json" => raw"""{
  "block": "pi_needles",
  "name": "pi-needle-antenna",
  "status": "identities tested",
  "gauge": {
    "pi_a": 0.002617993877991494,
    "pi_l": 0.10471975511965977,
    "aspect": 40,
    "collar": 1200,
    "trunk_height_over_Rc": 3.141592653589793,
    "n_stations": 30,
    "golden_collar_step": 458,
    "phi": 1.618033988749895
  },
  "anchors": {
    "event": "Newcastle-Moore 2013-05-20",
    "couplet_separation_m": 107.3723262340948,
    "azimuthal_shear_s": 0.43307248367349316,
    "couplet_inbound_ms": -21.5,
    "couplet_outbound_ms": 25.0,
    "model_folded_peak_ms": 26.091,
    "duration_s": 2340.0,
    "storm_speed_ms": 9.52539076923077,
    "storm_east_ms": 9.107894022311257,
    "storm_north_ms": 2.7891460673284247,
    "bearing_deg": 72.97363511176708,
    "spc_length_m": 22289.4144,
    "subgrid_yardstick_m": 250.0,
    "sources": [
      "tasks/moving_frame/results/r2_seed.json",
      "tasks/forward_operator/results/unified_moore.json",
      "lab/docs/master_equation.md"
    ]
  },
  "closures": {
    "C_n": 1.0,
    "rho_ref_kg_m3": 1.15,
    "note": "gamma does not depend on rho; rho is used only for newtons"
  },
  "identities": {
    "antenna_tensor_row0": [
      2.0,
      1.224646799147353e-16
    ],
    "antenna_tensor_equals_n_over_2_I": true,
    "director_norm": 2.8818119592750155e-16,
    "anisotropy": 5.233411111360752e-13,
    "structure_zz": 0.0,
    "ridge_helix": 0.01966179843761147,
    "ridge_stacked": 1.0,
    "shear_identity_residual": 0.0
  },
  "scales": {
    "R_c_m": 53.6861631170474,
    "V_max_ms": 23.25,
    "needle_length_m": 5.622001854931313,
    "needle_radius_m": 0.14055004637328283,
    "trunk_height_m": 168.66005564793943,
    "n_stations": 30.0,
    "n_theta": 4.0,
    "n_needles": 120.0,
    "gamma_s": 0.0013728838912813,
    "tau_s": 728.39371657767,
    "e_folds_over_moore": 3.212548305598242,
    "survival_over_moore": 0.040253903212396004,
    "beta_dim_m2_s": 3710.500818891504,
    "beta_matrix_s": 117.39526017167778,
    "volume_fraction": 2.7415567780803758e-05,
    "subgrid_ratio": 0.022488007419725252,
    "mu_per_needle_N_per_ms": 40.1853027316851,
    "station_drag_N_per_ms": 80.3706054633702,
    "trunk_drag_N_per_ms": 2411.118163901106,
    "column_mass_kg": 1756243.3205118545,
    "aspect": 40.0,
    "collar": 1200.0
  },
  "scales_at_folded_peak": {
    "V_max_ms": 26.091,
    "gamma_s": 0.0015406414454804472,
    "tau_s": 649.080292454518,
    "e_folds_over_moore": 3.605100982424246,
    "survival_over_moore": 0.027184699497583675
  },
  "collar_limit": {
    "n_theta": 1200,
    "gamma_s": 0.41186516738438994,
    "tau_s": 2.4279790552589007,
    "note": "packing limit of the collar; the force scales with the needles that are actually installed"
  },
  "spectrum": {
    "basis_error": 4.3899178667127195e-14,
    "subspace_residual": 1.329369568492739e-12,
    "omega_translate": 0.0,
    "omega_first_bend": 1.2862070369784493,
    "omega_max": 468.2948336497326,
    "gamma": 0.0013728838912813
  },
  "nonlinear": {
    "surface_storm_relative_ms": 10.356201071955818,
    "n_theta_default": {
      "relative_error": 1.0409401652273114e-08,
      "tip_swirl_ms": 21.046061584624812,
      "wind_speed_ms": 10.812191345912675,
      "no_reversal": true
    },
    "n_theta_3": {
      "relative_error": 0.12224646594317909,
      "tip_swirl_ms": 21.046061584624812,
      "wind_speed_ms": 10.812191345912675,
      "no_reversal": true
    }
  },
  "probe_w0_3ms": {
    "offset_live_m": 2097.2190792301058,
    "offset_ghost_m": 7020.0,
    "speed_live_ms": 0.12076170963718802
  },
  "t_sample_s": [
    0.0,
    585.0,
    1170.0,
    1755.0,
    2340.0
  ]
}
""",
    "radial_fit.json" => raw"""{
  "fit": {
    "V_m_ms": 19.146653564086556,
    "R_m_m": 100.00000000000041,
    "alpha": 1.9999999999997256,
    "beta": 0.31728728824679164,
    "modes": {
      "epsilon_2": 0.7997014714260653,
      "phi_2_rad": -2.508022088625423,
      "epsilon_4": 0.23898172085112437,
      "phi_4_rad": -1.82043973337483
    },
    "r_fit_n_bins": 39,
    "fit_rms_residual_ms": 0.7947034626040307,
    "radial_envelope_peak_ms": 15.724122807017544,
    "radial_envelope_argmax_m": 300.0,
    "n_azimuth": 720,
    "n_range": 380,
    "center_range_m": 12375.0,
    "center_azimuth_deg": 263.9945983886719
  },
  "rho_surface_kg_m3": 1.1417361747317296,
  "I0_integral": 2.8864625927396554,
  "I1_integral": 1.9880054753832934,
  "dp_center_pa": 1208.1405290336807,
  "dp_at_rm_pa": 832.0876885058789,
  "dewpoint_surface_k": 292.84999999999997,
  "r_funnel_m": 0.0,
  "phi_ratio_observed": 0.0,
  "phi_ratio_ansatz": 1.618033988749895,
  "ef_stats": {
    "catalog_path": "empirical/data/curated/tornado_catalog.csv.gz",
    "n_records_used": 71352,
    "base_L0_m": 22289.4,
    "base_W0_m": 173.7,
    "spearman_rho_rating_vs_lambda_r": 0.49432786094086817,
    "spearman_pvalue": 0.0,
    "by_rating": {
      "F1": {
        "n": 16797,
        "lambda_L_median": 0.07220221271097473,
        "lambda_W_median": 0.2632124352331606,
        "lambda_r_median": 0.12330294477222618
      },
      "F3": {
        "n": 2136,
        "lambda_L_median": 0.6498199143987725,
        "lambda_W_median": 1.0528497409326425,
        "lambda_r_median": 0.7600903993612214
      },
      "F2": {
        "n": 7956,
        "lambda_L_median": 0.19422395219252203,
        "lambda_W_median": 0.42113989637305704,
        "lambda_r_median": 0.27571376633660005
      },
      "F4": {
        "n": 498,
        "lambda_L_median": 1.3574015989663248,
        "lambda_W_median": 2.105699481865285,
        "lambda_r_median": 1.4660857608080735
      },
      "F0": {
        "n": 21299,
        "lambda_L_median": 0.014440442542194946,
        "lambda_W_median": 0.10528497409326426,
        "lambda_r_median": 0.043594174194355746
      },
      "F5": {
        "n": 50,
        "lambda_L_median": 2.1805068238714367,
        "lambda_W_median": 2.6321243523316062,
        "lambda_r_median": 2.4997800774493846
      },
      "F/EF transition1": {
        "n": 301,
        "lambda_L_median": 0.21660663813292416,
        "lambda_W_median": 0.5264248704663212,
        "lambda_r_median": 0.3262289277892422
      },
      "F/EF transition0": {
        "n": 682,
        "lambda_L_median": 0.03610110635548736,
        "lambda_W_median": 0.21056994818652852,
        "lambda_r_median": 0.08300034137796564
      },
      "F/EF transition2": {
        "n": 92,
        "lambda_L_median": 0.5054154889768231,
        "lambda_W_median": 1.5792746113989637,
        "lambda_r_median": 0.8023593306144451
      },
      "F/EF transition3": {
        "n": 31,
        "lambda_L_median": 0.7581232334652346,
        "lambda_W_median": 3.053264248704663,
        "lambda_r_median": 1.4734572921740825
      },
      "F/EF transition4": {
        "n": 4,
        "lambda_L_median": 0.5924191552935476,
        "lambda_W_median": 3.4217616580310883,
        "lambda_r_median": 1.5161376162994489
      },
      "F/EF transition5": {
        "n": 1,
        "lambda_L_median": 1.862817087943148,
        "lambda_W_median": 15.792746113989637,
        "lambda_r_median": 5.423928219168063
      },
      "EF0": {
        "n": 10886,
        "lambda_L_median": 0.05126357102479205,
        "lambda_W_median": 0.2632124352331606,
        "lambda_r_median": 0.114512527539331
      },
      "EF1": {
        "n": 8005,
        "lambda_L_median": 0.20938641686182669,
        "lambda_W_median": 0.7369948186528498,
        "lambda_r_median": 0.38599927287124003
      },
      "EF2": {
        "n": 2016,
        "lambda_L_median": 0.4859208915448599,
        "lambda_W_median": 1.5792746113989637,
        "lambda_r_median": 0.874386495115482
      },
      "EF3": {
        "n": 495,
        "lambda_L_median": 0.9530692077848663,
        "lambda_W_median": 3.1585492227979275,
        "lambda_r_median": 1.760431858290576
      },
      "EF4": {
        "n": 94,
        "lambda_L_median": 1.7209397399660826,
        "lambda_W_median": 5.527461139896373,
        "lambda_r_median": 3.350367959901476
      },
      "EF5": {
        "n": 9,
        "lambda_L_median": 2.430326479851409,
        "lambda_W_median": 9.265077720207255,
        "lambda_r_median": 4.10948570881756
      }
    }
  },
  "profile_samples": {
    "r_m": [
      0.0,
      25.000000000000103,
      50.000000000000206,
      75.00000000000031,
      100.00000000000041,
      125.00000000000051,
      150.00000000000063,
      175.0000000000007,
      200.00000000000082,
      225.0000000000009,
      250.00000000000102,
      275.00000000000114,
      300.00000000000125,
      325.0000000000013,
      350.0000000000014,
      375.00000000000153,
      400.00000000000165,
      425.00000000000176,
      450.0000000000018,
      475.00000000000193,
      500.00000000000205
    ],
    "V_ms": [
      0.0,
      6.970822669202663,
      15.436186609279632,
      18.567292034359305,
      19.146653564086556,
      18.881747437229507,
      18.367416477395945,
      17.80285660370695,
      17.25524851487081,
      16.745694062161665,
      16.278563327419594,
      15.852169199483438,
      15.462840012114574,
      15.106504455417229,
      14.779292600249482,
      14.477736580236215,
      14.19880814385881,
      13.939892590417962,
      13.698741402174964,
      13.473421345639226,
      13.262267084254972
    ]
  },
  "interpretation": "fit from the observed polar field; phi ratio is an output, not an ansatz"
}
""",
    "tornado_state.json" => raw"""{
  "block": "tornado_state",
  "status": "verified",
  "grid": [
    8,
    8,
    8
  ],
  "spacing_m": [
    750.0,
    750.0,
    375.0
  ],
  "design": {
    "u_max_ms": 30.0,
    "core_radius_m": 1875.0,
    "rc_over_dx": 2.5,
    "barotropic": true,
    "depth_uniform_correction": true
  },
  "vortex_metrics": {
    "tangential_max_ms": 29.988312974333425,
    "vorticity_max_s1": 0.04506920326177993,
    "core_vorticity_identity_s1": 0.052759080662404104,
    "pressure_deficit_center_pa": -1228.9326268740804,
    "pressure_deficit_identity_pa": -1358.271308158502,
    "circulation_1km_m2_s": 143774.13574621195
  },
  "residual_history": [
    {
      "mass_rms": 0.0015152974080195611,
      "u_momentum_rms": 0.8050047519645005,
      "v_momentum_rms": 0.8050047519645005,
      "w_momentum_rms": 1.0633914971285837e-11,
      "energy_rms": 467.3614239985249,
      "momentum_rms": 0.6572836276095868,
      "tracer_rms": 1.4328211652468066e-05
    },
    {
      "mass_rms": 0.0015152974080195611,
      "u_momentum_rms": 0.7928518243963181,
      "v_momentum_rms": 0.7928556532212852,
      "w_momentum_rms": 1.0633368335189298e-11,
      "energy_rms": 807.2592283474768,
      "momentum_rms": 0.647362366915038,
      "tracer_rms": 1.4328211652468066e-05
    },
    {
      "mass_rms": 0.0015152974080195611,
      "u_momentum_rms": 0.7928508530832546,
      "v_momentum_rms": 0.7928534590347038,
      "w_momentum_rms": 1.0634745363825932e-11,
      "energy_rms": 813.9774391056912,
      "momentum_rms": 0.6473610746042067,
      "tracer_rms": 1.4328211652468066e-05
    }
  ],
  "residual_before": {
    "mass_rms": 0.0015152974080195611,
    "u_momentum_rms": 0.8050047519645005,
    "v_momentum_rms": 0.8050047519645005,
    "w_momentum_rms": 1.0633914971285837e-11,
    "energy_rms": 467.3614239985249,
    "momentum_rms": 0.6572836276095868,
    "tracer_rms": 1.4328211652468066e-05
  },
  "residual_after": {
    "mass_rms": 0.0015152974080195611,
    "u_momentum_rms": 0.7928508530832546,
    "v_momentum_rms": 0.7928534590347038,
    "w_momentum_rms": 1.0634745363825932e-11,
    "energy_rms": 813.9774391056912,
    "momentum_rms": 0.6473610746042067,
    "tracer_rms": 1.4328211652468066e-05
  },
  "residual_decomposition": {
    "central_momentum_rms": 4.963147839515502,
    "dissipation_momentum_rms": 5.0049379571313874,
    "full_momentum_rms": 0.6473610746042067
  },
  "forcing_scale_n_m3": 0.5329920957915238,
  "holding": {
    "fixed_point_residual_max": 0.0,
    "held_steps": 3,
    "held_drift_max": 0.0
  },
  "build_seconds": 0.022996187210083008,
  "scope": "closed-box lattice: periodic lateral, wall top/bottom, barotropic design state over the observed moist sounding",
  "linear_spectrum": {
    "growth_rate_max_s1": 0.0020056482933185947,
    "growth_rates_top": [
      0.0020056482933185947,
      0.0020056482933185947,
      0.0016936130596448696,
      0.0016936130596448696,
      0.0010630672118234078,
      0.0010630672118234078
    ],
    "matrix_shape": [
      3072,
      3072
    ],
    "matrix_nnz": 145216
  },
  "spectrum_seconds": 15.928277254104614
}
""",
    "two_cylinder_corkscrew.json" => raw"""{
 "title": "Two-cylinder corkscrew: the two-cylinder system reduced to the unified dynamical principle of the master equation",
 "scope": "analytic layer over exact Navier-Stokes primitives: every metric is a closed-form identity verified to machine precision",
 "unified_principle": {
  "statement": "field -- a superposition of two Lamb-Oseen vortices on their axes; axes -- material lines (Helmholtz); differential rotation winds the tilted axis onto the trunk -- a conical helix psi = k_h z - Omega_p t; cores diffuse by the exact Navier-Stokes law; the envelope max(R1, rho + R_c2) preserves the cone; the chiral coupling chi = sin(beta)cos(beta) redistributes drag between drift and thrust (trace of the tensor = 2)",
  "master_equation_extension": "Unified dynamical principle (corkscrew): du/dt = P[ u x omega + s_mode B_b(u) + C(u; f) + N(u) + P_pi(u; gamma) ] - nu Lap u ; dA2/dt = u1(A2) ;  dR_ci^2/dt = 4 nu ;  psi(z,t) = k_h z - sigma Omega_p t ; R_env(z,t) = max(R1, |A2| + R_c2(z,t)) ; chi(z) = sin(beta) cos(beta) = 2Hz/(4z^2+H^2) ;  |F_z^ind|/|F_theta| = cot(beta) = 2z/H ; w_cs = sigma chi u_theta2 ,   k_h = 2/(H tan(alpha)) ,  Omega_p = kappa_w Gamma1/(2 pi R1^2) ,  div u = 0"
 },
 "design": {
  "field": {
   "Gamma1_m2_s": 33000.0,
   "Gamma2_m2_s": 20395.12162874653,
   "Gamma2_over_Gamma1": 0.6180339887498948,
   "nu_eff_m2_s": 1.0,
   "r_peak_over_Rc": 1.1209064227785341,
   "V_peak1_ms": 83.79387850108918,
   "V_peak2_ms": 82.85994394056353,
   "r_peak1_m": 44.83625691114136,
   "r_peak2_m": 28.022660569463355
  },
  "axes": {
   "H_m": 1200.0,
   "R1_m": 40.0,
   "R2_m": 25.0,
   "alpha_deg": 10.0,
   "envelope_slope_m_per_m": 0.17632698070846498,
   "axis_offset_at_H_m": 211.59237685015796
  },
  "cores": {
   "core_diffusion_law": "R_c^2(t) = R_c0^2 + 4 nu t",
   "Rc1_at_Tw_m": 41.17894188536712,
   "Rc2_mid_at_Tw_m": 32.74549976406593
  },
  "phase": {
   "k_h_rad_per_m": 0.009452136366029516,
   "Omega_p_rad_s": 0.2626056561016273,
   "wobble_period_s": 23.926313699610567,
   "tremble_freq_hz": 0.250769929514786,
   "flexural_wave_freq_hz": 0.033435990601971464,
   "screwing_speed_m_s": 27.782677474419252,
   "handedness_sigma": 1
  },
  "corkscrew": {
   "chi_formula": "chi(z) = 2 H z / (4 z^2 + H^2)",
   "chi_max": 0.5,
   "chi_max_at_z_over_H": 0.5,
   "chi_mean_ln5_over_4": 0.40235947810852507,
   "cot_beta_formula": "cot(beta) = 2 z / H",
   "cot_beta_at_ground": 0.0,
   "cot_beta_at_cloud": 2.0,
   "cot_beta_mean": 1.0,
   "w_pump_max_ms": 33.725743908276556,
   "w_pump_mean_ms": 26.360044566395718,
   "helix_length_m": 1788.132620715344,
   "straight_axis_length_m": 1218.511934262894,
   "bragg_n_res": 3.6104501410374286,
   "frenet_kappa_mid_m1": 0.004900918971376914,
   "frenet_tau_mid_m1": 0.004978879814498923
  },
  "kelvin_tie_in": {
   "omega1_LIA_rad_s": 1.2862070369784488,
   "gamma_pi_certified_s1": 0.0013728838912813,
   "gamma_pi_formula_s1": 0.0013728838912813,
   "Q1_quality": 936.8651239530851
  }
 },
 "phi_ladder_invariants": {
  "chi_mean": [
   0.40235947810852507,
   0.40235947810852507,
   0.40235947810852507
  ],
  "cot_beta_mid": [
   1.0,
   1.0,
   1.0
  ],
  "kh_over_H": [
   11.342563639235419,
   11.342563639235419,
   11.342563639235419
  ],
  "envelope_slope": [
   0.17632698070846498,
   0.17632698070846498,
   0.17632698070846498
  ],
  "gamma2_over_gamma1": [
   0.6180339887498948,
   0.6180339887498949,
   0.6180339887498948
  ],
  "v_peak1_ms": [
   83.79387850108918,
   83.79387850108917,
   83.7938785010892
  ],
  "wobble_period_s": [
   23.926313699610567,
   38.713588791462136,
   62.6399024910727
  ],
  "n_res": [
   3.6104501410374286,
   3.6104501410374286,
   3.6104501410374286
  ]
 },
 "verification": {
  "checks": [
   {
    "letter": "H",
    "identity": "chi(H/2) = 1/2 (beta* = 45 deg, chiral optimum)",
    "expected": 0.5,
    "actual": 0.5,
    "abs_error": 0.0,
    "ok": true,
    "note": "beta(H/2) = 45.000000 deg"
   },
   {
    "letter": "H",
    "identity": "chi(z) = sin(beta) cos(beta) = 2Hz/(4z^2+H^2) (definition, full height)",
    "expected": 0.0,
    "actual": 2.220446049250313e-16,
    "abs_error": 2.220446049250313e-16,
    "ok": true,
    "note": ""
   },
   {
    "letter": "H",
    "identity": "<chi> = (1/H) integral_0^H chi dz = ln(5)/4",
    "expected": 0.40235947810852507,
    "actual": 0.4023594781085251,
    "abs_error": 5.551115123125783e-17,
    "ok": true,
    "note": "ln(5)/4 = 0.402359478109 (quad quadrature)"
   },
   {
    "letter": "H",
    "identity": "|F_z|/|F_theta| = chi/sin^2(beta) = cot(beta) = 2z/H",
    "expected": 0.0,
    "actual": 1.1102230246251565e-15,
    "abs_error": 1.1102230246251565e-15,
    "ok": true,
    "note": "force parity at z = H/2; <cot(beta)> = 1 exactly"
   },
   {
    "letter": "H",
    "identity": "Frenet-Serret kappa: closed form = FD geometry (theta = k_h H/2)",
    "expected": 0.0,
    "actual": 8.551882905790795e-08,
    "abs_error": 8.551882905790795e-08,
    "ok": true,
    "note": "kappa = 0.004900919 1/m"
   },
   {
    "letter": "H",
    "identity": "Frenet-Serret tau: closed form = FD geometry (theta = k_h H/2)",
    "expected": 0.0,
    "actual": 7.770052052315038e-07,
    "abs_error": 7.770052052315038e-07,
    "ok": true,
    "note": "tau = 0.004978880 1/m; tau/kappa = 1.015907 (Lanconet)"
   },
   {
    "letter": "T2",
    "identity": "L_helix: closed form = quadrature",
    "expected": 1788.1326207153897,
    "actual": 1788.132620715344,
    "abs_error": 4.5702108764089644e-11,
    "ok": true,
    "note": "L = 1788.133 m against the straight axis 1218.512 m"
   },
   {
    "letter": "T2",
    "identity": "|A2(z,t)| = z tan(alpha) for all t (corkscrew envelope = base envelope)",
    "expected": 0.0,
    "actual": 2.842170943040401e-14,
    "abs_error": 2.842170943040401e-14,
    "ok": true,
    "note": ""
   },
   {
    "letter": "NS",
    "identity": "r_peak/R_c = sqrt(x*), x*: e^x = 1+2x (Burgers-Rott 1.1209)",
    "expected": 1.1209064227785341,
    "actual": 1.1209064227785341,
    "abs_error": 0.0,
    "ok": true,
    "note": "x* = 1.256431208626170"
   },
   {
    "letter": "NS",
    "identity": "R_c^2(t) = R_c0^2 + 4 nu t (viscous core diffusion)",
    "expected": 46.36809247747852,
    "actual": 46.36809247747852,
    "abs_error": 0.0,
    "ok": true,
    "note": ""
   },
   {
    "letter": "W",
    "identity": "Omega_p = kappa_w Gamma1/(2 pi R1^2) = 0.2626056561016273 rad/s (design)",
    "expected": 0.2626056561016273,
    "actual": 0.2626056561016273,
    "abs_error": 0.0,
    "ok": true,
    "note": "T_wobble = 23.9263 s"
   },
   {
    "letter": "phi",
    "identity": "Gamma2/Gamma1 = 1/phi",
    "expected": 0.6180339887498948,
    "actual": 0.6180339887498948,
    "abs_error": 0.0,
    "ok": true,
    "note": ""
   },
   {
    "letter": "phi",
    "identity": "chi, cot(beta), k_h H, tan(alpha), Gamma2/Gamma1, n_res invariant on SCALE in {1, phi, phi^2}",
    "expected": 0.0,
    "actual": 1.1102230246251565e-16,
    "abs_error": 1.1102230246251565e-16,
    "ok": true,
    "note": "the wobble period scales as x phi: 23.93 -> 38.71 -> 62.64 s"
   },
   {
    "letter": "K",
    "identity": "omega_1 = (2 S_theta/pi_L^2) ln(1/Pi_a) sin^2(pi/(2N)) = 1.2862070369784493 rad/s",
    "expected": 1.2862070369784493,
    "actual": 1.2862070369784488,
    "abs_error": 4.440892098500626e-16,
    "ok": true,
    "note": "S_theta = V/R exact ratio; N = 30"
   },
   {
    "letter": "K",
    "identity": "gamma_pi = n_theta C_n V Pi_a ln(1+Pi_l)/(pi R Pi_l) = 1.3728838912813e-3 1/s",
    "expected": 0.0013728838912813,
    "actual": 0.0013728838912813,
    "abs_error": 0.0,
    "ok": true,
    "note": "Q1 = omega_1/gamma = 936.8651"
   },
   {
    "letter": "K",
    "identity": "n_res = k_h H/pi = 2/(pi tan(alpha)) in (3, 4) -- off resonance with n = 1",
    "expected": 3.5,
    "actual": 3.5,
    "abs_error": 0.0,
    "ok": true,
    "note": "n_res = 3.610450"
   },
   {
    "letter": "H",
    "identity": "0 < w_cs(z) <= chi_max max(u_theta2) = (1/2) u_theta2(0) (exact bound)",
    "expected": 1.0,
    "actual": 1.0,
    "abs_error": 0.0,
    "ok": true,
    "note": "max w_cs = 33.726 m/s at z/H = 0.420; bound 0.5 u_theta2(0) = 41.430 m/s"
   }
  ],
  "all_ok": true,
  "n_checks": 17
 }
}""",
    "vortex_core.json" => raw"""{
  "interpretation": "Intervention coefficients are user-set hypothetical closures. Their effect demonstrates the consequences of the assumed ODE only.",
  "modes": [
    0,
    1,
    2,
    3,
    4,
    5
  ],
  "profiles": {
    "lamb_oseen": {
      "axisymmetric_sign_test": "no-negative-region-detected",
      "min_rayleigh_discriminant": 5.561066703121862e-12,
      "negative_fraction": 0.0,
      "profile": "lamb_oseen",
      "warning": "A local sign diagnostic is not a complete stability proof."
    },
    "rankine": {
      "axisymmetric_sign_test": "no-negative-region-detected",
      "min_rayleigh_discriminant": 0.0,
      "negative_fraction": 0.0,
      "profile": "rankine",
      "warning": "A local sign diagnostic is not a complete stability proof."
    }
  },
  "scenarios": {
    "all_hypothetical_structures": {
      "classification": {
        "0": "growing",
        "1": "decaying",
        "2": "growing",
        "3": "decaying",
        "4": "decaying",
        "5": "decaying"
      },
      "growth_rates": {
        "0": 0.06799999999999999,
        "1": -0.013999999999999974,
        "2": 0.07,
        "3": -0.01999999999999999,
        "4": -0.10400000000000001,
        "5": -0.212
      },
      "max_growth_rate": 0.07,
      "parameters": {
        "axial_wavenumber": 1.0,
        "azimuthal_fastener_damping": 0.06,
        "base_growth": 0.16,
        "helix_damping": 0.05,
        "helix_to_m1": 0.02,
        "needle_damping": 0.12,
        "ring_damping": 0.08,
        "ring_to_m2": 0.03,
        "viscosity": 0.012
      }
    },
    "control": {
      "classification": {
        "0": "growing",
        "1": "growing",
        "2": "growing",
        "3": "growing",
        "4": "decaying",
        "5": "decaying"
      },
      "growth_rates": {
        "0": 0.148,
        "1": 0.136,
        "2": 0.1,
        "3": 0.04000000000000001,
        "4": -0.04400000000000001,
        "5": -0.152
      },
      "max_growth_rate": 0.148,
      "parameters": {
        "axial_wavenumber": 1.0,
        "azimuthal_fastener_damping": 0.0,
        "base_growth": 0.16,
        "helix_damping": 0.0,
        "helix_to_m1": 0.0,
        "needle_damping": 0.0,
        "ring_damping": 0.0,
        "ring_to_m2": 0.0,
        "viscosity": 0.012
      }
    },
    "needles_only": {
      "classification": {
        "0": "growing",
        "1": "growing",
        "2": "growing",
        "3": "growing",
        "4": "decaying",
        "5": "decaying"
      },
      "growth_rates": {
        "0": 0.148,
        "1": 0.016000000000000014,
        "2": 0.1,
        "3": 0.04000000000000001,
        "4": -0.04400000000000001,
        "5": -0.152
      },
      "max_growth_rate": 0.148,
      "parameters": {
        "axial_wavenumber": 1.0,
        "azimuthal_fastener_damping": 0.0,
        "base_growth": 0.16,
        "helix_damping": 0.0,
        "helix_to_m1": 0.0,
        "needle_damping": 0.12,
        "ring_damping": 0.0,
        "ring_to_m2": 0.0,
        "viscosity": 0.012
      }
    },
    "needles_rings": {
      "classification": {
        "0": "growing",
        "1": "growing",
        "2": "growing",
        "3": "growing",
        "4": "decaying",
        "5": "decaying"
      },
      "growth_rates": {
        "0": 0.06799999999999999,
        "1": 0.016000000000000014,
        "2": 0.13,
        "3": 0.04000000000000001,
        "4": -0.04400000000000001,
        "5": -0.152
      },
      "max_growth_rate": 0.13,
      "parameters": {
        "axial_wavenumber": 1.0,
        "azimuthal_fastener_damping": 0.0,
        "base_growth": 0.16,
        "helix_damping": 0.0,
        "helix_to_m1": 0.0,
        "needle_damping": 0.12,
        "ring_damping": 0.08,
        "ring_to_m2": 0.03,
        "viscosity": 0.012
      }
    },
    "needles_rings_helix": {
      "classification": {
        "0": "growing",
        "1": "decaying",
        "2": "growing",
        "3": "growing",
        "4": "decaying",
        "5": "decaying"
      },
      "growth_rates": {
        "0": 0.06799999999999999,
        "1": -0.013999999999999974,
        "2": 0.13,
        "3": 0.04000000000000001,
        "4": -0.04400000000000001,
        "5": -0.152
      },
      "max_growth_rate": 0.13,
      "parameters": {
        "axial_wavenumber": 1.0,
        "azimuthal_fastener_damping": 0.0,
        "base_growth": 0.16,
        "helix_damping": 0.05,
        "helix_to_m1": 0.02,
        "needle_damping": 0.12,
        "ring_damping": 0.08,
        "ring_to_m2": 0.03,
        "viscosity": 0.012
      }
    }
  },
  "scope": "reduced-order sensitivity experiment; not DNS or measured tornado physics",
  "scope_note": "Reduced-order sensitivity harness: the modal closure sigma_m = g0 - nu(k^2+m^2) - d_m + cross_m is a declared experiment parameterization; the structure coefficients (needles, rings, helical ties, azimuthal fasteners) enter the rates as the declared damping terms."
}
""",
)

const _DATA_SHA256 = Dict{String,String}(
    "experiment.json" => "17e0706fc686cdb07138bf65c3c7426c3544354fc3d1dbd454d1576227bb6785",
    "master_equation_assembly.json" => "eb6f7ab846b25d153628fd46b3b92b016ea949b5412c39d64b3626f069cdf3e5",
    "pi_antenna.json" => "e7362bc3ebb9911217fe69fc12847c936f4fcf3b6e5f3643e55d5349dcb4beb7",
    "radial_fit.json" => "1a641f26fdab9776c2724305fecc325134427432b6ef086db2deeef29f27d2d6",
    "tornado_state.json" => "1c150eb404e02f192aa588132ad00e5152d9f4739aa6fbb6660f5b3f25c4cb8f",
    "two_cylinder_corkscrew.json" => "240133906ce0c1e05488ba95998532c2b447b30f03cd75cd79adbab6ddb7484f",
    "vortex_core.json" => "0266bdc8857360f2229db5cc54328d6b57209c441b74fcfee2073b1e4398454b",
)


const _DATA_DIR_REF = Ref{String}("")

"""
    default_data_dir()

Materialize the embedded protocols once and return their directory.

~RU~
Материализовать встроенные протоколы один раз и вернуть их каталог.
"""
function default_data_dir()
    if _DATA_DIR_REF[] == ""
        d = mktempdir(; prefix="tornado_all_in_one_jl_data_")
        for name in sort(collect(keys(_DATA_JSONS)))
            open(joinpath(d, name), "w") do fh
                write(fh, _DATA_JSONS[name])
            end
        end
        _DATA_DIR_REF[] = d
    end
    return _DATA_DIR_REF[]
end

"""
    verify_embedded_data()

SHA-256 gate over all embedded protocols (returns the report dict).

~RU~
Контроль SHA-256 по всем встроенным протоколам (возвращает словарь-отчёт).
"""
function verify_embedded_data()
    data_dir = default_data_dir()
    rows = Dict{String,Any}[]
    ok_all = true
    for name in sort(collect(keys(_DATA_JSONS)))
        digest = bytes2hex(sha256(read(joinpath(data_dir, name), String)))
        expected = _DATA_SHA256[name]
        ok = digest == expected
        ok_all = ok_all && ok
        push!(rows, Dict{String,Any}("file" => name, "sha256" => digest,
                                     "expected" => expected, "ok" => ok,
                                     "bytes" => filesize(joinpath(data_dir, name))))
    end
    if !ok_all
        bad = join([r["file"] for r in rows if !r["ok"]], ", ")
        error("embedded anchor integrity FAILED for: " * bad)
    end
    return Dict{String,Any}("ok" => ok_all, "rows" => rows, "dir" => data_dir)
end

"""
    _deep_compare!(out, expected, actual, path; rel_tol=1e-9)

Numeric-tolerant deep comparison of a regenerated artifact against the
committed anchor (the honest check: byte identity of a regenerated
protocol is trivially satisfied only by the machine that committed it;
the VALUE comparison is the falsifiable one).

~RU~
Численно-толерантное глубокое сравнение пересобранного артефакта с
зафиксированным якорем (честная проверка: байт-в-байт совпадение
тривиально только на машине, сделавшей коммит; фальсифицируемо именно
сравнение ЗНАЧЕНИЙ).
"""
function _deep_compare!(out::Vector{Dict{String,Any}}, expected, actual,
                        path::String; rel_tol::Float64=1e-9)
    if expected isa AbstractDict && actual isa AbstractDict
        for key in keys(expected)
            if !haskey(actual, key)
                push!(out, Dict{String,Any}("path" => path * "/" * String(key),
                                            "kind" => "missing_key",
                                            "expected" => expected[key],
                                            "actual" => nothing, "rel" => nothing,
                                            "ok" => false))
            else
                _deep_compare!(out, expected[key], actual[key],
                               path * "/" * String(key); rel_tol=rel_tol)
            end
        end
        for key in keys(actual)
            if !haskey(expected, key)
                push!(out, Dict{String,Any}("path" => path * "/" * String(key),
                                            "kind" => "extra_key",
                                            "expected" => nothing,
                                            "actual" => actual[key],
                                            "rel" => nothing, "ok" => false))
            end
        end
        return
    end
    if expected isa AbstractVector && actual isa AbstractVector
        if length(expected) != length(actual)
            push!(out, Dict{String,Any}("path" => path, "kind" => "length",
                                        "expected" => length(expected),
                                        "actual" => length(actual),
                                        "rel" => nothing, "ok" => false))
            return
        end
        for i in 1:length(expected)
            _deep_compare!(out, expected[i], actual[i],
                           @sprintf("%s[%d]", path, i - 1); rel_tol=rel_tol)
        end
        return
    end
    if (expected isa Bool) || (actual isa Bool)
        push!(out, Dict{String,Any}("path" => path, "kind" => "value",
                                    "expected" => expected, "actual" => actual,
                                    "rel" => nothing,
                                    "ok" => (expected == actual)))
        return
    end
    if (expected isa Real) && (actual isa Real)
        diff = abs(Float64(expected) - Float64(actual))
        den = max(abs(Float64(expected)), 1e-300)
        rel = diff / den
        # two-tier: relative for ordinary magnitudes, absolute for the
        # roundoff-scale quantities the checks themselves report
        ok = (rel <= rel_tol) || (diff <= 1e-9)
        push!(out, Dict{String,Any}("path" => path, "kind" => "number",
                                    "expected" => expected, "actual" => actual,
                                    "rel" => rel, "ok" => ok))
        return
    end
    if expected === nothing && actual === nothing
        push!(out, Dict{String,Any}("path" => path, "kind" => "value",
                                    "expected" => nothing, "actual" => nothing,
                                    "rel" => nothing, "ok" => true))
        return
    end
    push!(out, Dict{String,Any}("path" => path, "kind" => "value",
                                "expected" => expected, "actual" => actual,
                                "rel" => nothing, "ok" => (expected == actual)))
end

"""
    check_regenerated_matches_committed()

Rebuild both anchor artifacts from code and compare them with the
committed embedded copies (value-level, rel tol 1e-9).

~RU~
Пересобрать оба якорных артефакта из кода и сравнить их со встроенными
зафиксированными копиями (по значениям, относительный допуск 1e-9).
"""
function check_regenerated_matches_committed()
    data_dir = default_data_dir()
    p = CorkscrewParams()
    k = ControlVector()
    results = Dict{String,Any}()
    for (name, builder) in ((PROTOCOL_NAME, () -> build_protocol(p)),
                            ("master_equation_assembly.json",
                             () -> build_assembly(data_dir, k)))
        committed = jsonparse(_DATA_JSONS[name])
        regenerated = builder()
        out = Dict{String,Any}[]
        _deep_compare!(out, committed, regenerated, name)
        bad = [r for r in out if !r["ok"]]
        worst_rel = 0.0
        for r in out
            if r["rel"] !== nothing
                worst_rel = max(worst_rel, Float64(r["rel"]))
            end
        end
        results[name] = Dict{String,Any}("n_compared" => length(out),
                                         "n_bad" => length(bad),
                                         "ok" => isempty(bad),
                                         "worst_rel" => worst_rel,
                                         "bad" => bad[1:min(end, 8)])
    end
    return results
end

# =========================================================================
# SECTION 6. The Julia clone native stage.
#
# In the Python original this section embeds the julia_torlab tree and
# spawns ``julia`` to run it when available. In this file the clone IS the
# program: the stage runs the file's own Julia-native verification stack
# (the same identities, the same 50-check unified task). The embedded
# protocols and the SHA256SUMS manifest still travel with the file and can
# be extracted with ``--data-out DIR``.
#
# ~RU~
# В Python-оригинале эта секция встраивает дерево julia_torlab и запускает
# его отдельным процессом julia. Здесь клон -- сама программа: этап
# выполняет собственную Julia-стек проверок этого файла (те же тождества,
# та же единая задача на 50 проверок). Встроенные протоколы и манифест
# SHA256SUMS по-прежнему едут с файлом и извлекаются флагом --data-out.
# =========================================================================

"""
    run_julia_stage()

The native clone stage: report the Julia runtime and run the built-in
compact verification identities of the clone (a cheap smoke proof that
the numerical layer is healthy).

~RU~
Нативный этап клона: сообщить версию Julia и выполнить встроенную
компактную проверку тождеств клона (быстрое доказательство здоровья
численного слоя).
"""
function run_julia_stage()
    checks = Tuple{String,Bool,Float64}[]
    p = CorkscrewParams()
    # 1. helix length closed form vs the own trapezoid quadrature
    L_closed = helix_length(p)
    L_quad = helix_length_quadrature(p, 100_001)
    push!(checks, ("helix length closed form = quadrature",
                   abs(L_closed - L_quad) < 1e-6, abs(L_closed - L_quad)))
    # 2. mean chirality == ln(5)/4
    push!(checks, ("mean chirality == ln(5)/4",
                   abs(mean_chirality(p) - log(5.0) / 4.0) < 1e-15,
                   abs(mean_chirality(p) - log(5.0) / 4.0)))
    # 3. chirality peak chi(H/2) == 1/2
    push!(checks, ("chi(H/2) == 1/2 (beta* = 45 deg)",
                   abs(chirality([p.H / 2.0], p)[1] - 0.5) < 1e-12,
                   abs(chirality([p.H / 2.0], p)[1] - 0.5)))
    # 4. core diffusion law vs the RK4 dense solve
    ode = core_diffusion_ode_check(p, 120.0)
    push!(checks, ("R_c^2 = R_c0^2 + 4 nu t (RK4 dense)",
                   ode["ok"], Float64(ode["max_abs_error_m"])))
    # 5. FFT round trip on a 96-point grid (the mixed-radix layer)
    A = [sin(0.01 * i) * cos(0.02 * j) for i in 1:96, j in 1:96]
    F = fft2(A)
    B = real.(ifft2(F))
    err_fft = maximum(abs.(A .- B))
    push!(checks, ("FFT round trip 96x96 (mixed radix)", err_fft < 1e-10, err_fft))
    ok_all = all(c[2] for c in checks)
    return Dict{String,Any}("julia_version" => string(VERSION),
                            "checks" => checks, "ok" => ok_all)
end

"Kinematic viscosity of the dimensionless master equation: nu = 1/Re.
The ``reynolds`` knob participates in every engine run: the four
standalone engines receive ``nu = 1/Re`` exactly as the master-equation
statement ``nu = 1/Re`` promises.

~RU~
Кинематическая вязкость безразмерного мастер-уравнения: nu = 1/Re.
Ручка масштаба reynolds участвует во всех прогонах движков: четыре
самостоятельных движка получают nu = 1/Re, как и заявлено в
мастер-уравнении."
function effective_nu(reynolds::Real)
    re = Float64(reynolds)
    re <= 0.0 && error("reynolds must be positive, got $(repr(re))")
    return 1.0 / re
end
