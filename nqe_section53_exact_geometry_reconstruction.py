"""
Clean-room exact geometry primitives for NQE Section 53 reconstruction.

Status: RECONSTRUCTION SCAFFOLD.
This module does not contain the Section 53 domain polygon or the 64-triangle
certificate. Those must be supplied from a frozen, source-grounded specification.
No historical provenance is claimed.

All coordinates are fractions.Fraction. No floating-point tolerance is used.
The overlap test rejects positive-area interior overlap; shared edges/vertices
are permitted. Domain containment assumes a convex polygon supplied in cyclic
order. Coverage is inferred only when containment, pairwise interior
disjointness, and exact total-area equality all pass.
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations
from typing import Iterable, Sequence

Point = tuple[Fraction, Fraction]
Polygon = tuple[Point, ...]
Triangle = tuple[Point, Point, Point]


def Q(value: int | str | Fraction) -> Fraction:
    """Parse an exact rational. Decimal strings are rejected intentionally."""
    if isinstance(value, Fraction):
        return value
    if isinstance(value, int):
        return Fraction(value)
    if not isinstance(value, str):
        raise TypeError(f"Expected int, Fraction, or rational string; got {type(value)}")
    if "." in value or "e" in value.lower():
        raise ValueError(f"Non-rational decimal notation is forbidden: {value!r}")
    return Fraction(value)


def point(x: int | str | Fraction, y: int | str | Fraction) -> Point:
    return (Q(x), Q(y))


def cross(a: Point, b: Point, c: Point) -> Fraction:
    """Signed 2D cross product (b-a) x (c-a)."""
    return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])


def signed_double_area(poly: Sequence[Point]) -> Fraction:
    if len(poly) < 3:
        return Fraction(0)
    return sum(
        poly[i][0] * poly[(i + 1) % len(poly)][1]
        - poly[(i + 1) % len(poly)][0] * poly[i][1]
        for i in range(len(poly))
    )


def area(poly: Sequence[Point]) -> Fraction:
    return abs(signed_double_area(poly)) / 2


def normalize_convex_polygon(poly: Sequence[Point]) -> Polygon:
    """Validate a strictly convex polygon in cyclic order; return CCW order."""
    pts = tuple(poly)
    if len(pts) < 3 or len(set(pts)) != len(pts):
        raise ValueError("Polygon must have at least three distinct vertices")
    if signed_double_area(pts) == 0:
        raise ValueError("Polygon has zero area")

    signs = []
    for i in range(len(pts)):
        z = cross(pts[i], pts[(i + 1) % len(pts)], pts[(i + 2) % len(pts)])
        if z == 0:
            raise ValueError("Polygon has collinear consecutive vertices")
        signs.append(1 if z > 0 else -1)
    if any(s != signs[0] for s in signs):
        raise ValueError("Polygon is not strictly convex or vertices are not cyclically ordered")
    return pts if signed_double_area(pts) > 0 else tuple(reversed(pts))


def validate_triangle(tri: Triangle) -> None:
    if len(set(tri)) != 3:
        raise ValueError("Triangle has repeated vertices")
    if cross(*tri) == 0:
        raise ValueError("Triangle is degenerate")


def point_in_convex_polygon(p: Point, poly: Polygon) -> bool:
    """Boundary-inclusive containment for a CCW convex polygon."""
    return all(cross(poly[i], poly[(i + 1) % len(poly)], p) >= 0
               for i in range(len(poly)))


def triangle_contained_in_domain(tri: Triangle, domain: Polygon) -> bool:
    # A triangle is the convex hull of its vertices. In a convex domain,
    # checking all three vertices suffices for containment.
    return all(point_in_convex_polygon(v, domain) for v in tri)


def _projection(poly: Sequence[Point], axis: Point) -> tuple[Fraction, Fraction]:
    vals = [p[0] * axis[0] + p[1] * axis[1] for p in poly]
    return min(vals), max(vals)


def _edge_normals(poly: Sequence[Point]) -> Iterable[Point]:
    for i in range(len(poly)):
        a, b = poly[i], poly[(i + 1) % len(poly)]
        dx, dy = b[0] - a[0], b[1] - a[1]
        yield (-dy, dx)


def interiors_overlap_positive_area(poly_a: Sequence[Point],
                                    poly_b: Sequence[Point]) -> bool:
    """
    Exact separating-axis test for convex polygons.
    Returns True iff no edge-normal axis separates them with zero-or-positive gap.
    Touching at an edge or vertex is allowed; positive-area overlap is rejected.
    """
    axes = list(_edge_normals(poly_a)) + list(_edge_normals(poly_b))
    for axis in axes:
        if axis == (0, 0):
            continue
        a_min, a_max = _projection(poly_a, axis)
        b_min, b_max = _projection(poly_b, axis)
        # Equality means touching only along a supporting line, not interior overlap.
        if a_max <= b_min or b_max <= a_min:
            return False
    return True


@dataclass(frozen=True)
class GeometryReport:
    domain_area: Fraction
    triangle_count: int
    total_triangle_area: Fraction
    all_nondegenerate: bool
    all_contained: bool
    pairwise_interiors_disjoint: bool
    area_matches_domain: bool

    @property
    def coverage_pass(self) -> bool:
        return (
            self.all_nondegenerate
            and self.all_contained
            and self.pairwise_interiors_disjoint
            and self.area_matches_domain
        )


def validate_triangulation(
    domain_vertices: Sequence[Point],
    triangles: Sequence[Triangle],
    *,
    expected_domain_area: Fraction | None = None,
) -> GeometryReport:
    """
    Validate a triangulation of a convex polygon using exact rational arithmetic.

    expected_domain_area is optional and must come from a separately frozen
    derivation. It is not silently assumed to be 2.
    """
    domain = normalize_convex_polygon(domain_vertices)
    if not triangles:
        raise ValueError("Certificate contains no triangles")

    normalized_tris: list[Triangle] = []
    for tri in triangles:
        validate_triangle(tri)
        # Normalize orientation to CCW for consistent polygon operations.
        normalized_tris.append(tri if cross(*tri) > 0 else (tri[0], tri[2], tri[1]))

    all_contained = all(triangle_contained_in_domain(t, domain) for t in normalized_tris)
    total_area = sum((area(t) for t in normalized_tris), Fraction(0))
    pairwise_disjoint = True
    for a, b in combinations(normalized_tris, 2):
        if interiors_overlap_positive_area(a, b):
            pairwise_disjoint = False
            break

    domain_area = area(domain)
    if expected_domain_area is not None and domain_area != expected_domain_area:
        raise ValueError(
            f"Domain area derived from vertices is {domain_area}, "
            f"but frozen specification says {expected_domain_area}"
        )

    return GeometryReport(
        domain_area=domain_area,
        triangle_count=len(normalized_tris),
        total_triangle_area=total_area,
        all_nondegenerate=True,
        all_contained=all_contained,
        pairwise_interiors_disjoint=pairwise_disjoint,
        area_matches_domain=(total_area == domain_area),
    )
