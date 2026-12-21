# operator_loschmidt_echo_49x648 on ibm_kingston

Marty Oelrich, Tony Mangnall. Credasis Inc. Sessions 18 to 20 December 2026.

**Value: 0.835 ± 0.006** (one standard error; bounds 0.830 to 0.841, exact ratio interval). Three sessions on the same qubits and inputs, pooled.

Every measured number below is printed by `recompute.py` from the files in this folder.

## What was run

- **Circuit.** The tracker file `49Q_OLE_circuit_L_3_b_0.25_delta0.15.qasm`, unmodified; the copy we used is in `circuits/`. Observable Z52 Z59 Z72.
- **Estimator.** Global rescaling: the circuit's signal m divided by the signal F of the same circuit with its rz(0.3) removed (delta = 0, exact value 1), run in the same jobs on the same qubits. f = m / F.
- **Inputs.** 32 random computational basis states, drawn once with a fixed seed, the same 32 in all three sessions; 17 of one sign, 15 of the other. Each shot's value is the input's sign times the parity of the three measured bits.
- **Sessions.** Three sessions on ibm_kingston (IBM Quantum open plan): 18 December 01:50 UTC, 19 December 14:46 UTC, 20 December 19:06 UTC. SamplerV2, gate twirling on, measurement twirling off, repetition delay 100 microseconds, other options at the service defaults; circuits compiled to the device's gates on a fixed qubit map at optimization level 0. Each session began with a job that ran the delta = 0 circuit alone on four candidate sets of 49 qubits; it chose the same set each time. The value uses none of that data, and it is not in this folder. Then chunks: each holds, per input, 2,000 shots of the circuit and 1,200 of its delta = 0 version.
- **Other circuits in the same jobs.** Each chunk job also carried other circuits on the same qubits. Among them is a second, 150-shot sample of the same pair; its bits are included (`ds`, `rs`) and used only for the pre-set condition and the exclusion rule below. The others are not used and their bits are not in this folder.
- **Fixed before each session,** in a written rule that is not part of this folder:
  - The first chunk is recorded and not used.
  - A used chunk is excluded if the delta = 0 signal of its 150-shot sample falls more than 3 of its errors below the median of the used chunks. No chunk met this in any session.
  - The session stops when the error of f, pooled over its used chunks, is at or below 0.0118. The stop uses the error only, never f. The error is the larger of the shot error and a jackknife over the 32 inputs.
  - The 150-shot sample must read within 3 of its errors of 0.808 to 0.824, the hardware and Monte Carlo values listed for this instance. It read 0.886 ± 0.035, 0.867 ± 0.034 and 0.809 ± 0.030, and passed each time.
- **Cost.** 330 QPU seconds for the three sessions by the fall in the account balance (81, 81 and 168); 317 by the job records (the 18 December selection job's record shows 0 s). This includes the qubit-selection jobs, the unused first chunks and the other circuits. 640,000 shots of the circuit and 384,000 of its delta = 0 version enter the value.

## Each session and the pooled value

| Session | Used chunks | Error after each used chunk | f after each used chunk | f | Error | From the exact value |
|---|---|---|---|---|---|---|
| 18 December | 3 | 0.016, 0.012, 0.010 | 0.822, 0.830, 0.839 | 0.839 | 0.010 | +1.7 errors |
| 19 December | 3 | 0.017, 0.013, 0.010 | 0.840, 0.842, 0.839 | 0.839 | 0.010 | +1.7 errors |
| 20 December | 4 | 0.020, 0.014, 0.012, 0.010 | 0.844, 0.824, 0.830, 0.830 | 0.830 | 0.010 | +0.7 errors |
| **Pooled** (all 10 used chunks) | 10 | | | **0.835** | **0.006** | **+2.3 errors** |

The three sessions were run one at a time under the same rule. The decision to pool them was made on 21 December, after all three had been seen, so that every session run under this rule is reported rather than one chosen. Each session alone lies within 2 errors of the exact value; only the pool reaches +2.3.

The pooled value treats the ten used chunks as one measurement: f = (sum of m) / (sum of F), with the jackknife taken over the 32 inputs the sessions share. Errors: shot 0.0054; jackknife over the inputs 0.0055, the larger and the one stated. The 95% interval is 0.824 to 0.847. The three sessions agree with one value (chi-square 0.67 on 2, p 0.71). Per-chunk m, F and f for every session are printed by `recompute.py`.

## Against the exact value

The exact value of this observable, 0.822488318, is reported in an open third-party submission to the tracker (issue 256, not a listed entry). Each session alone lies within 2 errors of it. The pooled value is 0.0128 above it (1.6%), 2.3 errors (two-sided p 0.027), and the exact value lies below the 95% interval.

## Checks

| Check | Result |
|---|---|
| Error of f at or below 0.0118 in each session | 0.0098, 0.0096, 0.0098 |
| 150-shot sample within 3 errors of 0.808 to 0.824 | passed in all three sessions |
| Chunks excluded by the rule | none |
| The device's published calibration for these 49 qubits at the start and end of each session | no entry changed in any session; on 18 and 19 December it was re-dated during the session, not re-measured, so this is not a stability check |

## What this value does not show

1. **Agreement at greater depth.** This is one circuit with a known answer. It says nothing directly about the deeper instances.
2. **Independent inputs between sessions.** The three sessions share their 32 inputs and their qubits; the pooled error accounts for that.
3. **Balanced inputs.** 17 inputs have one sign and 15 the other. With the two sign classes weighted equally, the pooled value is 0.8350.
4. **A steady device within sessions.** Chi-square p of the delta = 0 and circuit signals across used chunks: 18 December 0.012 and 0.017; 19 December 0.93 and 0.88; 20 December 0.025 and 0.011.
5. **Stability to single sessions and inputs.** With one session removed the pooled value is 0.834 to 0.839; with one input removed, 0.833 to 0.838; with the unused first chunks included, 0.834.
6. **More than one device.** One device, three sessions over three days.

## Files

| File | What |
|---|---|
| `recompute.py`, `RECOMPUTE_OUTPUT.txt` | recomputes every number above from the bits; its output (Python 3, numpy) |
| `session_<date>.json` | for each session: how the jobs were run, times, IBM job ids, QPU seconds, shots, account balance before and after, the qubit map, what was fixed before it, the value recorded at the time |
| `circuits/` | the tracker circuit file as we used it |
| `inputs.json` | the 32 inputs and their signs; how the bit files are laid out |
| `<date>/chunk<k>_bits.npz` | every measured bit of the three observable qubits, per input, for the circuit and its delta = 0 version, and for their 150-shot second sample |
| `<date>/device_calibration_at_start.json`, `<date>/device_calibration_at_end.json` | the device's published calibration, as pulled at the start and end of each session |

The bits of the other 46 measured qubits were kept and are not in this folder.
