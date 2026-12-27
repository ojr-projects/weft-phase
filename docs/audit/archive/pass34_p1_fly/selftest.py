"""Pass 34: run the builder's self-tests, then break each safeguard and confirm the tests fail. Usage: python -O -B selftest.py MODE WORKDIR"""
import sys; sys.path[:0] = [".", "investigations/rotational_origin"]
from pathlib import Path
import stage2_p1_fly_feasibility as S
mode, S.C_SO = sys.argv[1], Path(sys.argv[2]) / f"st_{sys.argv[1]}.so"
if mode == "no_buffer": S.INV_BP_PAD_BP = 0
if mode in ("whole_block", "one_strand", "main_arms_only"):
    src = Path(S.__file__).read_text(); 
    a, b = {"whole_block": ("dup_t[t_name][t_s0:t_e0] |= hit", "dup_t[t_name][t_s0:t_e0] = True"), "one_strand": ("lo = q_sz - q_e1\n            hi = q_sz - q_s1 + 1\n        if lo", "lo = q_s1 - 1\n            hi = q_e1\n        if lo"),
            "main_arms_only": ("raw_blocks.append((q_name, q_s1, q_e1, q_strand))", "raw_blocks.append((q_name, q_s1, q_e1, q_strand)) if t_name in dm6_seqs else None")}[mode]
    if src.count(a) != 1: sys.exit(f"pattern count {src.count(a)}")
    exec(compile(src.replace(a, b).replace('if __name__ == "__main__":', "if False:"), S.__file__, "exec"), S.__dict__); S.C_SO = Path(sys.argv[2]) / f"st_{mode}.so"
if mode == "drop_inversions":
    src = Path(S.__file__).read_text(); a = 'if ftype in ("top", "syn", "inv"):'
    exec(compile(src.replace(a, 'if ftype in ("top", "syn"):').replace('if __name__ == "__main__":', "if False:"), S.__file__, "exec"), S.__dict__); S.C_SO = Path(sys.argv[2]) / f"st_{mode}.so"
S.run_self_test()
