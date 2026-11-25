# gmsh/2d/plate_inclusion/inclusion_shapes.jl — Création des inclusions (cercle, ellipse, carré, triangle)
# (fusion de 5 fichiers, sans modification)

# ---------- ex create_circular_inclusion.jl ----------
"""
    create_circular_inclusion(x, y, radius, voids)

    Create a circular inclusion in GMSH.

    # Arguments
    - "x": x-coordinate of center
    - "y": y-coordinate of center
    - "radius": Radius of circle
    - "voids": Whether to create void (true) or material (false)

    # Returns
    Tuple containing:
    - "loop": Curve loop tag
    - "surface": Surface tag (nothing if voids=true)
    - "boundary": List of circular arc tags

    # Notes
    - Creates circle using four circular arcs
    - For voids, no surface is created
""" function create_circular_inclusion(x, y, radius, voids)

    # Creation of points and arcs

    center = gmsh.model.geo.addPoint(x, y, 0.0)
    point_top = gmsh.model.geo.addPoint(x, y + radius, 0.0)
    point_right = gmsh.model.geo.addPoint(x + radius, y, 0.0)
    point_bottom = gmsh.model.geo.addPoint(x, y - radius, 0.0)
    point_left = gmsh.model.geo.addPoint(x - radius, y, 0.0)

    C1 = gmsh.model.geo.addCircleArc(point_top, center, point_right)
    C2 = gmsh.model.geo.addCircleArc(point_right, center, point_bottom)
    C3 = gmsh.model.geo.addCircleArc(point_bottom, center, point_left)
    C4 = gmsh.model.geo.addCircleArc(point_left, center, point_top)
    C = [C1, C2, C3, C4]

    loop = gmsh.model.geo.addCurveLoop([C1, C2, C3, C4])
    surface = voids ? nothing : gmsh.model.geo.addPlaneSurface([loop])


    return loop, surface, C
end

# ---------- ex create_elliptical_inclusion.jl ----------
"""
    create_elliptical_inclusion(x, y, a, b, θ, voids)

    Create an elliptical inclusion in GMSH.

    # Arguments
    - "x": x-coordinate of center
    - "y": y-coordinate of center
    - "a": Semi-major axis length
    - "b": Semi-minor axis length
    - "θ": Rotation angle in radians
    - "voids": Whether to create void (true) or material (false)

    # Returns
    Tuple containing:
    - "loop": Curve loop tag
    - "surface": Surface tag (nothing if voids=true)
    - "boundary": List of elliptical arc tags

    # Notes
    - Creates ellipse using four elliptical arcs
    - Applies rotation after creation
""" function create_elliptical_inclusion(
    x, y, a, b, θ, voids, to_rotate)

    # Creation of points and arcs
   
    center = gmsh.model.geo.addPoint(x, y, 0.0)
    point_top = gmsh.model.geo.addPoint(x, y + b, 0.0)
    point_right = gmsh.model.geo.addPoint(x + a, y, 0.0)
    point_bottom = gmsh.model.geo.addPoint(x, y - b, 0.0)
    point_left = gmsh.model.geo.addPoint(x - a, y, 0.0)

    C1 = gmsh.model.geo.addEllipseArc(point_top, center, point_right, point_right)
    C2 = gmsh.model.geo.addEllipseArc(point_right, center, point_bottom, point_bottom)
    C3 = gmsh.model.geo.addEllipseArc(point_bottom, center, point_left, point_left)
    C4 = gmsh.model.geo.addEllipseArc(point_left, center, point_top, point_top)

    C = [C1, C2, C3, C4]
    
    loop = gmsh.model.geo.addCurveLoop([C1, C2, C3, C4])
    surface = voids ? nothing : gmsh.model.geo.addPlaneSurface([loop])
    
    # Rotate the square around its center
    if surface !== nothing
        rotate = [(2, surface)]                    # rotate the surface
    else
        rotate = [(1, l) for l in C]           # rotate the 4 lines

    end
    if to_rotate
        gmsh.model.geo.rotate([rotate], x, y, 0.0, 0.0, 0.0, 1.0, θ)
    end
    
    return loop, surface, C
end

# ---------- ex create_square_inclusion.jl ----------
"""
    create_square_inclusion(x, y, size1, size2, θ, voids)

    Create a rotated square inclusion in GMSH.

    # Arguments
    - "x": x-coordinate of center
    - "y": y-coordinate of center
    - "size1": Length of side 1
    - "size2": Length of side 2
    - "θ": Rotation angle in radians
    - "voids": Whether to create void (true) or material (false)

    # Returns
    Tuple containing:
    - "loop": Curve loop tag
    - "surface": Surface tag (nothing if voids=true)
    - "boundary": List of line tags

    # Notes
    - Creates square centered at (x,y) and applies rotation
""" function create_square_inclusion(x, y, size1, size2, θ,voids, to_rotate)
   
 
    a = size1 / 2
    b = size2 / 6
    
    # Creation of points and lines
    plate_points = [
        gmsh.model.geo.addPoint(x - a, y - b, 0.0),
        gmsh.model.geo.addPoint(x + a, y - b, 0.0),
        gmsh.model.geo.addPoint(x + a, y + b, 0.0),
        gmsh.model.geo.addPoint(x - a, y + b, 0.0)
    ]

    plate_lines = [
        gmsh.model.geo.addLine(plate_points[1], plate_points[2]),
        gmsh.model.geo.addLine(plate_points[2], plate_points[3]),
        gmsh.model.geo.addLine(plate_points[3], plate_points[4]),
        gmsh.model.geo.addLine(plate_points[4], plate_points[1])
    ]


    plate_loop = gmsh.model.geo.addCurveLoop(plate_lines)
    surface = voids ? nothing : gmsh.model.geo.addPlaneSurface([plate_loop])
    
    # Rotate the square around its center
    if surface !== nothing
        rotate = [(2, surface)]                    # rotate the surface
    else
        rotate = [(1, l) for l in plate_lines]           # rotate the 4 lines
    end
    if to_rotate
        gmsh.model.geo.rotate(rotate, x, y, 0.0, 0.0, 0.0, 1.0, θ)
    end
    return plate_loop, surface, plate_lines
end

# ---------- ex create_triangular_inclusion.jl ----------
"""
    create_triangular_inclusion(x, y, side_length, θ, voids)

    Create an equilateral triangular inclusion in GMSH.

    # Arguments
    - "x": x-coordinate of center
    - "y": y-coordinate of center
    - "side_length": Length of triangle sides
    - "θ": Rotation angle in radians
    - "voids": Whether to create void (true) or material (false)

    # Returns
    Tuple containing:
    - "loop": Curve loop tag
    - "surface": Surface tag (nothing if voids=true)
    - "boundary": List of line tags

    # Notes
    - Creates equilateral triangle centered at (x,y) and applies rotation
""" function create_triangular_inclusion(x, y, side_length, θ, voids, to_rotate )
    height = sqrt(3) / 2 * side_length 
   
    # Creation of points and lines
    
    point1 = gmsh.model.geo.addPoint(x, y + 2 * height / 3, 0.0)
    point1 = gmsh.model.geo.addPoint(x, y + 2 * height / 3, 0.0)
    point2 = gmsh.model.geo.addPoint(x - side_length / 2, y - height / 3, 0.0)
    point3 = gmsh.model.geo.addPoint(x + side_length / 2, y - height / 3, 0.0)

    L1 = gmsh.model.geo.addLine(point1, point2)
    L2 = gmsh.model.geo.addLine(point2, point3)
    L3 = gmsh.model.geo.addLine(point3, point1)
    L = [L1, L2, L3]

    loop = gmsh.model.geo.addCurveLoop([L1, L2, L3])
    surface = voids ? nothing : gmsh.model.geo.addPlaneSurface([loop])
   
    # Rotate the square around its center
    if surface !== nothing
        rotate = [(2, surface)]                    # rotate the surface
    else
        rotate = [(1, l) for l in L]           # rotate the 4 lines
    end
    if to_rotate
        gmsh.model.geo.rotate([rotate], x, y, 0.0, 0.0, 0.0, 1.0, θ)
    end
    
    return loop, surface, L
end

# ---------- ex create_inclusion.jl ----------
function polygons_intersect(poly1::Vector{Tuple{Float64,Float64}}, poly2::Vector{Tuple{Float64,Float64}})

    axes1 = get_axes(poly1)
    axes2 = get_axes(poly2)
    axes = vcat(axes1, axes2)

    for axis in axes
        proj1 = [p[1]*axis[1] + p[2]*axis[2] for p in poly1]
        proj2 = [p[1]*axis[1] + p[2]*axis[2] for p in poly2]
        if maximum(proj1) < minimum(proj2) || maximum(proj2) < minimum(proj1)
            return false
        end
    end
    return true
end

function get_rotated_rectangle(x::Float64, y::Float64, width::Float64, height::Float64, θ::Float64)
    half_w = width / 2
    half_h = height / 2
    
    local_corners = [(-half_w, -half_h), ( half_w, -half_h),
                     ( half_w,  half_h), (-half_w,  half_h)]
    
    rotated_corners = [( x + cos(θ)*pt[1] - sin(θ)*pt[2],
                          y + sin(θ)*pt[1] + cos(θ)*pt[2] ) for pt in local_corners]
    return rotated_corners
end

function get_rotated_triangle(x::Float64, y::Float64, s::Float64, θ::Float64)
   
    h = s * sqrt(3)/2
    local_triangle = [(0.0, 2*h/3), (-s/2, -h/3), (s/2, -h/3)]
    rotated_triangle = [( x + cos(θ)*pt[1] - sin(θ)*pt[2],
                           y + sin(θ)*pt[1] + cos(θ)*pt[2] ) for pt in local_triangle]
    return rotated_triangle
end

function get_rotated_ellipse(x::Float64, y::Float64, a::Float64, b::Float64, θ::Float64; n::Int=20)
    points = Tuple{Float64,Float64}[]
    for i in 0:(n-1)
        t = 2*pi*i/n
        # Point on the ellipse in local coordinates
        local_point = (a*cos(t), b*sin(t))
        # Rotate and translate
        rotated_point = ( x + cos(θ)*local_point[1] - sin(θ)*local_point[2],
                          y + sin(θ)*local_point[1] + cos(θ)*local_point[2] )
        push!(points, rotated_point)
    end
    return points
end

"""
    create_inclusion(
        shape::Symbol, 
        x::Float64, 
        y::Float64, 
        size::Tuple{Float64, Float64}, 
        θ,
        existing_inclusions,
        voids
    )

    Create a single inclusion with collision checking.

    # Arguments
    - "shape": Shape of inclusion (":circle", ":square", ":ellipse", ":triangle")
    - "x": x-coordinate of center
    - "y": y-coordinate of center
    - "size": Tuple of size parameters (interpretation depends on shape)
    - "θ": Rotation angle in radians
    - "existing_inclusions": List of already placed inclusions
    - "voids": Whether to create void (true) or material inclusion (false)

    # Returns
    Tuple containing curve loop, surface, and boundary tags, or nothing if collision detected

    # Notes
    - Uses Separating Axis Theorem for precise collision detection
    - Supports rotated shapes
    - Delegates to shape-specific creation functions after collision check
"""
function create_inclusion(
    shape::Symbol, 
    x::Float64, 
    y::Float64, 
    size::Tuple{Float64, Float64}, 
    θ,
    existing_inclusions,
    voids,
    to_rotate)
    
    for inc in existing_inclusions
        if length(inc) == 5
            existing_x, existing_y, size1, size2, existing_θ = inc
        else
            existing_x, existing_y, size1, size2 = inc
            existing_θ = 0.0
        end

        if shape == :circle
            r_new = size[1]
            r_existing = size1
            dist = sqrt((x - existing_x)^2 + (y - existing_y)^2)
            if dist < (r_new + r_existing)
                return nothing
            end
        elseif shape == :square
            # Compute corners of the rotated rectangles.
            new_poly = get_rotated_rectangle(x, y, size[1], size[2], θ)
            existing_poly = get_rotated_rectangle(existing_x, existing_y, size1, size2, existing_θ)
            if polygons_intersect(new_poly, existing_poly)
                return nothing
            end
        elseif shape == :ellipse
            # Approximate ellipse boundary with polygon.
            new_poly = get_rotated_ellipse(x, y, size[1], size[2], θ)
            existing_poly = get_rotated_ellipse(existing_x, existing_y, size1, size2, existing_θ)
            if polygons_intersect(new_poly, existing_poly)
                return nothing
            end
        elseif shape == :triangle
            # Compute vertices of the rotated triangle.
            new_poly = get_rotated_triangle(x, y, size[1], θ)
            existing_poly = get_rotated_triangle(existing_x, existing_y, size1, existing_θ)
            if polygons_intersect(new_poly, existing_poly)
                return nothing
            end
        else
            error("Unknown shape: $shape")
        end
    end

    if shape == :circle
        return create_circular_inclusion(x, y, size[1], voids)
    elseif shape == :square
        return create_square_inclusion(x, y, size[1], size[2], θ, voids, to_rotate)
    elseif shape == :triangle
        return create_triangular_inclusion(x, y, size[1], θ, voids, to_rotate)
    elseif shape == :ellipse
        return create_elliptical_inclusion(x, y, size[1], size[2], θ, voids, to_rotate)
    else
        error("Unknown shape: $shape")
    end
end

function get_axes(poly)
    axes = Tuple{Float64,Float64}[]
    n = length(poly)
    for i in 1:n
        j = i % n + 1  
        edge = (poly[j][1] - poly[i][1], poly[j][2] - poly[i][2])
        # Compute normal (perpendicular vector)
        normal = (-edge[2], edge[1])
        mag = sqrt(normal[1]^2 + normal[2]^2)
        if mag != 0
            normal = (normal[1]/mag, normal[2]/mag)
        end
        push!(axes, normal)
    end
    return axes
end
