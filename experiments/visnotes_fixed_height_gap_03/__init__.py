"""Phase A/B core fixes, bit-exact speedups, and experiment scripts for visnotes_fixed_height_gap_03."""

from experiments.visnotes_fixed_height_gap_03.core_fast import (
    Vis35Cache,
    batch_count_face_pair_crossings_fast,
    build_layout_context_fast,
    compute_congestion_at_delta_eff_fast,
    compute_window_crossing_table_fast,
    evaluate_band_mvar_full_width,
    evaluate_band_mvar_truncated,
    evaluate_gap_layout_metrics_fast,
    solve_normalized_wf_custom,
)

__all__ = [
    "Vis35Cache",
    "batch_count_face_pair_crossings_fast",
    "build_layout_context_fast",
    "compute_congestion_at_delta_eff_fast",
    "compute_window_crossing_table_fast",
    "evaluate_band_mvar_full_width",
    "evaluate_band_mvar_truncated",
    "evaluate_gap_layout_metrics_fast",
    "solve_normalized_wf_custom",
]
