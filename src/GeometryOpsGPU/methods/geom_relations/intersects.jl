"""
    intersects(poly1::ArrayPolygon, poly2::ArrayPolygon)

Whether the polygons have a point in common, in their interiors or on their boundaries, as
`GO.intersects(poly1, poly2)`: the opposite of [`disjoint`](@ref GeometryOpsGPU.disjoint).
Polygons that only touch intersect.
"""
intersects(poly1::ArrayPolygon, poly2::ArrayPolygon) = !disjoint(poly1, poly2)
