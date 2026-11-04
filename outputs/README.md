# Outputs of the checks

The output of every command in [CHECKS.md](../CHECKS.md), exactly as printed, from one run of each (Python 3.9 on a
laptop, `python3 -I -B scripts/<command>` from an empty folder). `checkP_480_960_961.txt` is from a Linux machine
with Python 3.13, because the laptop run was stopped at two minutes. To compare with your own run, ignore the
timings.

| file | command |
|---|---|
| v5_rig_sk.txt | `v5_rig_sk.py 1/4 1/3 1e-11 6` |
| v5_rig_fixed_251_1000_997_3000.txt | `v5_rig_sk.py 251/1000 997/3000 1e-11 6` |
| v5_rig_fixed_2501_10000_9997_30000.txt | `v5_rig_sk.py 2501/10000 9997/30000 1e-11 6` |
| v5_sk.txt | `v5_sk.py 1/4 1/3` |
| constants.txt | `constants.py` |
| consts_I5_omega.txt | `consts_I5_omega.py` |
| latG_N.txt | `lattice_GP.py G N` for N = 301, 421, 601, 1009, 1201 |
| checkP_360_720_S.txt, checkP_480_960_S.txt | `check_P_above1.py 1/360 720 S 5`, `check_P_above1.py 1/480 960 S 5` |
| checkP_control_no5.txt | `check_P_above1.py 1/360 720 721 5 no5` |
| latP_360_720_S.txt, latP_480_960_S.txt | `lattice_GP.py P 1/360 720 S 5`, `lattice_GP.py P 1/480 960 S 5` |
| latP5_control.txt | `lattice_GP.py P5 1/360 720 721 5` |
| random_P_1.txt, random_P_2.txt | `random_P.py 1 1500000`, `random_P.py 2 1500000` |
| random_P_R5_3.txt | `random_P_R5.py 3 1000000` |
| fixed_eps_fake_0.txt, fixed_eps_fake_1e-3.txt | `fixed_eps_fake.py 0`, `fixed_eps_fake.py 1/1000` |
| repeated_gss_N.txt | `repeated_parts_gss.py N` for N = 301, 421, 601, 1009 |
