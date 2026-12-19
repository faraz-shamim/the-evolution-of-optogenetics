"""Frozen configuration (protocol v1). Changing any value after the freeze requires a logged amendment."""
SEED = 20261215
COHORT = dict(rec_region="Thalamus", rec_hemisphere="left", stim_region="ALM", stim_hemisphere="left", genotype="Ai32 x PV-Cre")
LIGHT = dict(power=1.5, period="delay", gx=1.5, gy=2.5)
MAX_START_TO_START = 30.0          # s
# windows relative to pole_out_time (delay start) unless stated
W_PRIMARY = (0.65, 1.25)
W_SENS = {"S1": (0.30, 1.25), "S2": (0.0, 0.60), "S3": (0.0, 1.25)}
W_NC_REL_POLE_IN = (0.30, 1.20)    # negative-control window on trial t-1, relative to pole_in_time of t-1
W_SAME_TRIAL = (0.020, 0.120)      # after nominal onset = pole_out_time
MIN_RATE = 1.0                     # spikes/s in primary window, session-wide, condition blind
MIN_UNITS = 3
MIN_CELL = 3
K_BLOCKS = 5
PURGE = 2
MIN_TRAIN_PER_INSTR = 20
MARGIN = 0.10
BOOT_BLOCK = 10
N_BOOT = 2000
PERM_BLOCK = 20
N_PERM = 2000
N_SPLIT = 500
OBS_HORIZON = 5.25                 # s after trial start_time: conservative end of the stored spike interval (trial-wise last stored spike: median 5.38 s, 1st percentile 5.26 s, maximum 5.49 s; p5i_coverage_check.py); used by the coverage-aware re-specification only
