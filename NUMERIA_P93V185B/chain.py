"""Exact endpoint checks for the V142 transition and later cumulative sums."""

from NUMERIA_P93V183.consolidate import check_consolidation

SOURCE_SCALE = 1 << 800


def outward(lower, upper, denominator):
    if any(type(value) is not int for value in (lower, upper, denominator)) or denominator <= 0 or lower > upper:
        raise ValueError("invalid endpoint scaling")
    return lower // denominator, -((-upper) // denominator)


def project_coordinate(coefficients, responses, scale=SOURCE_SCALE):
    """Tight enclosure on the response lattice for one coordinate of R^T a."""
    lower = upper = 0
    for coefficient, endpoints in zip(coefficients, responses, strict=True):
        lo, hi = endpoints
        if any(type(value) is not int for value in (coefficient, lo, hi)) or lo > hi:
            raise ValueError("invalid exact signed input")
        a, b = coefficient*lo, coefficient*hi
        lower += min(a, b)
        upper += max(a, b)
    return outward(lower, upper, scale)


def require_encloses(stored, actual):
    if not stored[0] <= actual[0] <= actual[1] <= stored[1]:
        raise ValueError("stored interval excludes the recomputed enclosure")


def verify_additions(anchor, rows, expected_links=40, *, expected_panel_sets=None):
    """Check supplied normalized receipts after independent source admission.

    The caller authenticates original bytes and audits the lossless adapter.
    'anchor' is V142 in C=R^T B coordinates already. Each row carries the
    increment and following total. Nothing is transformed or rerounded here.
    """
    previous = anchor
    count = 0
    for increment, current in rows:
        if not increment[1]:
            raise ValueError("empty historical increment")
        if expected_panel_sets is not None and (count >= len(expected_panel_sets)
                                                or increment[1] != expected_panel_sets[count]):
            raise ValueError("wrong panels for this historical increment")
        check_consolidation(previous, increment, current)
        previous = current
        count += 1
    if count != expected_links or (expected_panel_sets is not None and count != len(expected_panel_sets)):
        raise ValueError("wrong number of cumulative additions")
    return previous


# Panel ranges in the public V143–V182 reports. V175 skips panel 150,
# already assembled before V142, so its bounding interval is not a batch.
V142_PANELS = frozenset({93, 94, 95, 98, 99, 100, 101, 102, 109, 150, 332})
PUBLISHED_RANGES = (
    (333, 348), (316, 331), (307, 315), (302, 306), (297, 301), (292, 296),
    (287, 291), (282, 286), (277, 281), (272, 276), (267, 271), (262, 266),
    (253, 261), (248, 252), (243, 247), (238, 242), (233, 237), (228, 232),
    (223, 227), (218, 222), (213, 217), (208, 212), (203, 207), (198, 202),
    (190, 197), (185, 189), (180, 184), (175, 179), (170, 174), (165, 169),
    (160, 164), (155, 159), (149, 154), (144, 148), (139, 143), (134, 138),
    (127, 133), (122, 126), (115, 121), (110, 114),
)


def check_report_coverage(root):
    """Check public range accounting and extract the expected increment hashes."""
    import re

    from NUMERIA_P93V183.audit import reconstruct_partition

    covered = set(V142_PANELS)
    expected = set(reconstruct_partition()["assembled_reported"])
    pattern = re.compile(r"(?:incremental contribution|new contribution|partial band4|band5|last16-CD[.]json[.]gz)\s+([0-9a-f]{64})")
    pins = []
    for version, (first, last) in enumerate(PUBLISHED_RANGES, 143):
        delta = set(range(first, last+1))
        if version == 175:
            delta.remove(150)
        if delta & covered:
            raise ValueError(f"repeated panel at V{version}")
        covered |= delta
        report = (root / f"NUMERIA_P93V{version}/README.md").read_text(encoding="utf-8")
        matches = pattern.findall(report)
        if len(set(matches)) != 1:
            raise ValueError(f"increment hash missing or ambiguous at V{version}")
        pins.append({"version": version, "sha256": matches[0], "panels": sorted(delta)})
    if covered != expected:
        raise ValueError("coverage disagrees with V182 partition")
    return pins

def verify_historical_additions(root, anchor, rows):
    """Replay normalized original sums for the precise public panel groups."""
    if anchor[1] != V142_PANELS:
        raise ValueError("wrong V142 initial panel set")
    panels = [set(record["panels"]) for record in check_report_coverage(root)]
    return verify_additions(anchor, rows, expected_panel_sets=panels)
