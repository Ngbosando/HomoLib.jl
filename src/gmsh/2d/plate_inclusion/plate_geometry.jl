# gmsh/2d/plate_inclusion/plate_geometry.jl — Plaque, groupes physiques et placement des inclusions
# (fusion de 3 fichiers, sans modification)

# ---------- ex define_physical_groups.jl ----------
"""
    define_physical_groups(
        plate_lines, plate_surface, inclusion_surfaces, inclusion_borders, num_inclusions
    )

    Define physical groups in GMSH model.

    # Arguments
    - "plate_lines": List of plate boundary line tags
    - "plate_surface": Plate surface tag
    - "inclusion_surfaces": List of inclusion surface tags
    - "inclusion_borders": List of inclusion boundary curves
    - "num_inclusions": Number of inclusions

    # Returns
    Tuple containing:
    - Physical group tags for plate boundaries (B_B, B_D, B_H, B_G)
    - List of inclusion frontier tags

    # Notes
    - Creates physical groups for boundaries and domains
    - Assigns meaningful names to groups
    - Returns tags for later node extraction
""" function define_physical_groups(
    plate_lines, plate_surface, inclusion_surfaces, inclusion_borders, num_inclusions)
    
    B_B = gmsh.model.addPhysicalGroup(1, [plate_lines[1]], 1, "Bottom1")
    B_D = gmsh.model.addPhysicalGroup(1, [plate_lines[2]], 2, "Top1")
    B_H = gmsh.model.addPhysicalGroup(1, [plate_lines[3]], 3, "Right1")
    B_G = gmsh.model.addPhysicalGroup(1, [plate_lines[4]], 4, "Left1")

    gmsh.model.addPhysicalGroup(2, [plate_surface])
    gmsh.model.setPhysicalName(2, 1, "Plate")
    gmsh.model.addPhysicalGroup(2, [inclusion_surfaces...])
    gmsh.model.setPhysicalName(2, 2, "Inclusions")

    inclusion_frontier = Int64[]
    for i in 1:num_inclusions
        BC = gmsh.model.addPhysicalGroup(1, inclusion_borders[i])
        push!(inclusion_frontier, BC)
    end

    return B_B, B_D, B_H, B_G, inclusion_frontier
end

# ---------- ex create_plate.jl ----------
"""
    create_plate(plate_width, plate_height)

    Create a rectangular plate geometry in GMSH.

    # Arguments
    - "plate_width": Width of the plate (x-direction)
    - "plate_height": Height of the plate (y-direction)

    # Returns
    Tuple containing:
    - "plate_loop": Curve loop tag of the plate boundary
    - "plate_lines": List of line tags for plate edges

    # Notes
    - Creates a rectangle with corners at (0,0) to (width,height)
    - Returns geometry tags for further operations
""" function create_plate(
    plate_width, 
    plate_height)

    plate_points = [
        gmsh.model.geo.addPoint(0.0, 0.0, 0.0),
        gmsh.model.geo.addPoint(plate_width, 0.0, 0.0),
        gmsh.model.geo.addPoint(plate_width, plate_height, 0.0),
        gmsh.model.geo.addPoint(0.0, plate_height, 0.0)
    ]

    plate_lines = [
        gmsh.model.geo.addLine(plate_points[1], plate_points[2]),
        gmsh.model.geo.addLine(plate_points[2], plate_points[3]),
        gmsh.model.geo.addLine(plate_points[3], plate_points[4]),
        gmsh.model.geo.addLine(plate_points[4], plate_points[1])
    ]

    plate_loop = gmsh.model.geo.addCurveLoop(plate_lines)

    return plate_loop, plate_lines
end

# ---------- ex generate_inclusions.jl ----------
"""
    generate_transfinite_plate_with_inclusions(
        plate_width,
        plate_height,
        volume_fraction,
        output_file,
        shape,
        N_inclu,
        element_type,
        element_order,
        node_div_inc,
        node_div_mat;
        voids=false,
        show_gui=false,
        rdn=false
    )

    Generate a 2D plate with multiple inclusions using GMSH.

    # Arguments
    - "plate_width": Width of the plate (x-direction)
    - "plate_height": Height of the plate (y-direction)
    - "volume_fraction": Target volume fraction of inclusions
    - "output_file": Base name for output files
    - "shape": Inclusion shape (":circle", ":square", ":ellipse", or ":triangle")
    - "N_inclu": Initial number of inclusions to attempt
    - "element_type": Element type symbol (e.g., :Tri3, :Quad4)
    - "element_order": Element order (1 for linear, 2 for quadratic, etc.)
    - "node_div_inc": Number of nodes along inclusion boundaries
    - "node_div_mat": Number of nodes along plate boundaries

    # Keyword Arguments
    - "voids=false": Whether inclusions should be voids (default: false)
    - "show_gui=false": Whether to display the GMSH GUI (default: false)
    - "rdn=false": Whether inclusions should be randomly distributed (default: false)

    # Returns
    Tuple containing:
    - Boundary node indices (ind_G, ind_D, ind_B, ind_H, ind_C)
    - Element connectivity matrix
    - Node coordinates (nodes_x, nodes_y)
    - Element phase assignments
    - Physical groups information
    - Border nodes dictionary

    # Notes
    - Uses transfinite interpolation for structured meshing
    - Automatically adjusts inclusion sizes to achieve target volume fraction
    - Supports periodic boundary conditions
    - Includes boundary layer refinement around inclusions for quad elements
"""
function generate_inclusions(volume_fraction, 
                          plate_width, 
                          plate_height, 
                          shape, 
                          N_inclu,
                          voids,
                          rdn,
                          to_rotate)

    # INITIALIZATION AND PARAMETERS

        inclusion_loops = Int[]
        inclusion_surfaces = Int[]
        inclusion_borders = []
        existing_inclusions = []

        volume_total_inclusions = volume_fraction
        attempt_count = 0
        max_attempts = 1e4

    # SHAPE-SPECIFIC SIZE CALCULATIONS

        if shape == :circle
            r = plate_width * sqrt(volume_fraction / (N_inclu * π))   
            b = r    
        elseif shape == :square
            k = 0.5
            r = plate_width * sqrt(volume_fraction / (N_inclu * k))   
            b = k * r   
        elseif shape == :ellipse
            k = 0.5
            r = plate_width * sqrt(volume_fraction / (N_inclu * k * π))   
            b = k * r * π 
        elseif shape == :triangle
            k = 0.5
            r = plate_width * sqrt(volume_fraction / (N_inclu * k * 2))   
            b = k * r * 2  
        else 
            error("Unknown shape: $shape")
            gmsh.finalize()
        end

        remaining_volume = volume_total_inclusions
        attempt_inclu = 0
        num_inclusions = 0

    # HELPER FUNCTIONS

        function triangle_margins(r, θ)
            v1 = (-r/2, -r/3)
            v2 = ( r/2, -r/3)
            v3 = (0, 2r/3)
            # Rotation function
            rotate(v, θ) = (cos(θ)*v[1] - sin(θ)*v[2], sin(θ)*v[1] + cos(θ)*v[2])
            rv1 = rotate(v1, θ)
            rv2 = rotate(v2, θ)
            rv3 = rotate(v3, θ)
            margin_x = maximum(abs.([rv1[1], rv2[1], rv3[1]]))
            margin_y = maximum(abs.([rv1[2], rv2[2], rv3[2]]))
            return margin_x, margin_y
        end

    # INCLUSION GENERATION LOOP

        while remaining_volume >= 1e-3 && attempt_count < 1e3 
            attempt_count += 1
            θ = 2*pi*rand() - pi  

                if shape == :circle
                    margin_x = r
                    margin_y = r
                elseif shape == :square
                    half_side = r/2
                    margin_x = half_side * (abs(cos(θ)) + abs(sin(θ)))
                    margin_y = margin_x
                elseif shape == :ellipse
                    margin_x = sqrt((r*cos(θ))^2 + (b*sin(θ))^2)
                    margin_y = sqrt((r*sin(θ))^2 + (b*cos(θ))^2)
                elseif shape == :triangle
                    margin_x, margin_y = triangle_margins(r, θ)
                else
                    error("Unknown shape: $shape")
                end

                if margin_x > plate_width/2 || margin_y > plate_height/2
                    continue
                end

           
            if rdn == true
                # Random point placement 
                xmin = margin_x
                xmax = plate_width - margin_x
                ymin = margin_y
                ymax = plate_height - margin_y
                x = xmin + (xmax - xmin)*rand()
                y = ymin + (ymax - ymin)*rand()
            else
                x = plate_width / 2
                y = plate_height / 2
            end
                result = create_inclusion(
                    shape,
                    x, 
                    y, 
                    (r, b),
                    θ,
                    existing_inclusions,
                    voids,
                    to_rotate
                )

                if result !== nothing
                    loop, surface, border = result
                    
                    push!(existing_inclusions, (x, y, r, b, θ))
                    push!(inclusion_loops, loop)
                    voids ? nothing : push!(inclusion_surfaces, surface)
                    push!(inclusion_borders, border)
                    num_inclusions += 1 

                    # Update remaining volume based on shape
                    if shape == :circle
                        remaining_volume -= (π * r^2) / plate_width^2
                    elseif shape == :square
                        remaining_volume -= (r * b) / plate_width^2
                    elseif shape == :triangle
                        remaining_volume -= ((r * b) / 2) / plate_width^2
                    elseif shape == :ellipse
                        remaining_volume -= (π * r * b) / plate_width^2
                    end

                    attempt_inclu = 0 
                else
                    attempt_inclu += 1
                end

            # ADAPTIVE SIZE ADJUSTMENT

                if attempt_inclu == max_attempts
                    N_inclu += 1 
                    
                    if shape == :circle
                        r = plate_width * sqrt(remaining_volume / (N_inclu * π))       
                    elseif shape == :square
                        k = 0.5
                        r = plate_width * sqrt(remaining_volume / (N_inclu * k))   
                        b = k * r
                    elseif shape == :ellipse
                        k = 0.5
                        r = plate_width * sqrt(remaining_volume / (N_inclu * k * π))   
                        b = k * r * π
                    elseif shape == :triangle
                        k = 0.5
                        r = plate_width * sqrt(remaining_volume / (N_inclu * k * 2))   
                        b = k * r * 2
                    else 
                        println("Unknown shape: $shape")
                    end
                    
                    attempt_inclu = 0  
                end
        end

    return inclusion_loops, inclusion_surfaces, inclusion_borders, num_inclusions
end
