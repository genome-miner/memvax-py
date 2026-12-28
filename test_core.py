from memvax_core import (
    clean_sequence,
    analyze_topology,
    calculate_surface_score,
    antigenicity_normalization,
    find_usable_region,
    calculate_acs,
)

assert clean_sequence(" mkt\nl*") == "MKTL"

topo = analyze_topology("MKT")
assert topo["tm_count"] == 0
assert topo["surface_score"] == 20

for bad in ("", "MKX"):
    try:
        analyze_topology(bad)
        raise SystemExit("FAIL: bad input was accepted")
    except ValueError:
        pass

assert calculate_surface_score(0, True) == 100
assert calculate_surface_score(1, True) == 85
assert calculate_surface_score(2, True) == 70
assert calculate_surface_score(3, True) == 50
assert calculate_surface_score(5, True) == 35
assert calculate_surface_score(0, False) == 20
assert calculate_surface_score(2, False) == 5

assert antigenicity_normalization(-3) == 0
assert antigenicity_normalization(0) == 12.5
assert antigenicity_normalization(3) == 25
assert antigenicity_normalization(9) == 25
assert antigenicity_normalization(None) is None

assert find_usable_region("A" * 100, 20, [(40, 59)]) == (60, 99)
assert find_usable_region("A" * 100, 0, []) == (0, 99)

assert calculate_acs(25, 25, 25, 25, 25) == 100
assert calculate_acs(0, 0, 0, 0, 0) == 0
assert calculate_acs(20, 10, 25, 25, 5) == 71.0
assert calculate_acs(None, 1, 1, 1, 1) is None

print("ALL TESTS PASSED")