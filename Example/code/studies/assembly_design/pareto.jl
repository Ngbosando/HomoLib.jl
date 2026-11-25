"""
Objectives of the study, all of them minimised. The question the sweep answers is
which admissible architectures transmit the least vibration, and the answer is
only meaningful against what that costs: a structure can always be made quiet by
making it heavier and dearer, so mass and price belong in the comparison.

The feasibility constraints, fatigue, bearing life, stiffness, thermal growth and
bolting, are not objectives: a candidate that violates one of them is not a
trade-off, it is out of the study, and a candidate that passes gains nothing from
passing twice as widely. They were already enforced when the concept space was
generated, and putting one of them here as well would count it twice and inflate
the front: adding the fatigue factor takes it from nine architectures to seventy
seven without separating anything.

Two objectives are kept, and the resonance margin is not one of them. Maximising
a margin without a ceiling rewards over-design: a machine that never exceeds its
operating range gains nothing from a critical speed at six times that range
rather than at twice it, yet an unbounded objective ranks the first above the
second. The margin is therefore a threshold to clear, applied when the concept
space is generated, and nothing more. The evidence that this is the right
treatment is that the front does not move: the same three architectures come out
whether the margin is set at fifteen per cent or at one hundred, so the answer
depends on there being a threshold and not on where it is drawn.

Three objectives are left. Mass and price are nearly independent of each other
and are the two things the margin is actually paid for. The third is how far the
shaft actually moves at its running speed under the residual unbalance a balanced
pulley is allowed to keep, which answers a different question from the margin:
the margin says how far the resonances are, the amplitude says how much the
machine moves when it is nowhere near them. The response is linear in the balance
grade, so the ranking does not depend on the grade that was assumed, only the
figures do. It earns its place by the measurement: adding it brings a second
architecture onto the front, where adding the margin as an objective brings back
the over-designed ones instead.

The band averaged transmissibility is deliberately absent. It ranks almost
exactly like the speed ceiling and with a perverse sign: over a fixed band, a
soft structure puts its modes inside the band and collects the isolation that
exists above them, so it scores better than a stiff one whose transmissibility
stays at unity throughout. It is kept in the dataset as a diagnostic, not as a
thing to optimise.

The transfer to the shaft output is absent for a duller reason: it ranks the
candidates almost inversely to the ceiling, so keeping both would weigh the same
statement twice.

The third number on each objective is the resolution below which two candidates
are not held to differ. Plain dominance compares to the last digit, so a design
survives on being twenty grammes lighter on one and a half kilogrammes: a gap
with no existence in a workshop, below the spread of the model that produced it,
and yet enough to keep a candidate out of reach of one that beats it everywhere
else. Twenty five grammes and five euros are the smallest differences worth
acting on here, about one and a half per cent of the assembly on either count.
"""
const PARETO_OBJECTIVES = [
    ("rotating_mass_kg", :minimise, 0.025),
    ("market_cost_EUR", :minimise, 5.0),
    ("unbalance_amplitude_um", :minimise, 0.010),
]

"""
Tolerance under which two candidates are not separated by the model. The paired
mesh study measured a scatter of about four per cent on the finite element
quantities, so a gap narrower than that is noise and not a preference.
"""
const INDISTINGUISHABLE_TOLERANCE = 0.05

"""
Front at a stated resolution: the objectives are placed on a grid whose cell is
the smallest difference worth acting on, one candidate is kept per cell, and
dominance is then read on the cells rather than on the raw numbers.

The grid is what makes the answer stable. Relaxing dominance by a tolerance
instead is not transitive, and the front then grows and shrinks as the tolerance
is turned; on the grid it only shrinks, and here it settles on a single
architecture from twenty five grammes onwards and stays there up to a hundred and
fifty. Which candidate represents its cell is decided by the tie break, so the
margin that costs nothing is what separates designs the objectives cannot.
"""
function resolved_front(objectives::Matrix{Float64}, resolutions::Vector{Float64},
                        tie_break::Vector{Float64})
    length(resolutions) == size(objectives, 2) ||
        error("One resolution is required per objective.")
    all(>(0.0), resolutions) || error("Every resolution must be positive.")
    cells = hcat([floor.(objectives[:, column] ./ resolutions[column])
                  for column in axes(objectives, 2)]...)
    representative = Dict{Vector{Float64}, Int}()
    for row in axes(cells, 1)
        cell = cells[row, :]
        current = get(representative, cell, 0)
        (current == 0 || tie_break[row] > tie_break[current]) &&
            (representative[cell] = row)
    end
    candidates = sort(collect(Base.values(representative)))
    front = Int[]
    for candidate in candidates
        dominated = any(candidates) do other
            other != candidate &&
                all(cells[other, :] .<= cells[candidate, :]) &&
                any(cells[other, :] .< cells[candidate, :])
        end
        dominated || push!(front, candidate)
    end
    isempty(front) && error("The resolved front is empty.")
    return front
end

"""
Pareto rank by successive peeling: rank 1 is the non-dominated front, rank 2 the
front of what remains once rank 1 is removed, and so on. A candidate dominates
another when it is at least as good on every objective and strictly better on at
least one.
"""
function pareto_ranks(objectives::Matrix{Float64})
    count = size(objectives, 1)
    ranks = zeros(Int, count)
    remaining = collect(1:count)
    current_rank = 1
    while !isempty(remaining)
        front = Int[]
        for candidate in remaining
            dominated = false
            for other in remaining
                other == candidate && continue
                if all(objectives[other, :] .<= objectives[candidate, :]) &&
                   any(objectives[other, :] .< objectives[candidate, :])
                    dominated = true
                    break
                end
            end
            dominated || push!(front, candidate)
        end
        # A cycle cannot happen with a strict dominance rule, but an empty front
        # would loop for ever, so it is caught rather than assumed away.
        isempty(front) && error("Pareto peeling produced an empty front.")
        for candidate in front
            ranks[candidate] = current_rank
        end
        remaining = setdiff(remaining, front)
        current_rank += 1
    end
    return ranks
end

"""
Compromise point of a front, the architecture a reader should look at first when
nothing dominates anything.

Every objective is rescaled on the front so that zero is the best value reached
and one the worst, then the point retained is the one whose worst rescaled
objective is the smallest. It is the Chebyshev compromise: the architecture that
is never far behind the leader on any single count, which is what "the knee of
the trade-off" means once there are more than two axes and the curve can no
longer be looked at.

Candidates the objectives cannot separate are then broken apart on the resonance
margin. This is the one place the margin belongs in a comparison: between two
designs that cost the same and weigh the same, the one that keeps its critical
speeds further away is free, whereas ranking the whole population on that margin
would have bought it with material nobody asked for.

It is a reading aid and nothing more. It carries no preference between mass and
price, so a reader who has one should weigh the front themselves.
"""
function pareto_compromise(objectives::Matrix{Float64}, ranks::Vector{Int};
                           tie_break::Union{Nothing, Vector{Float64}} = nothing)
    front = findall(==(1), ranks)
    isempty(front) && error("The front is empty, so it has no compromise point.")
    length(front) == 1 && return first(front)
    scaled = Matrix{Float64}(undef, length(front), size(objectives, 2))
    for column in axes(objectives, 2)
        values = objectives[front, column]
        span = maximum(values) - minimum(values)
        scaled[:, column] = span > 0.0 ? (values .- minimum(values)) ./ span :
                            zeros(length(front))
    end
    worst_of_each = [maximum(scaled[row, :]) for row in axes(scaled, 1)]
    best = minimum(worst_of_each)
    tie_break === nothing && return front[argmin(worst_of_each)]
    tied = findall(score -> score <= best + INDISTINGUISHABLE_TOLERANCE, worst_of_each)
    return front[tied[argmax(tie_break[front[tied]])]]
end

"""
Separation of a candidate from its nearest critical speed, in the dimensionless
form used to state resonance rules.

`S = min |f_n - k N / 60| / (k N / 60)` over the modes, the orders and the speed
range. Started from rest the range begins at zero, so an order that reaches a
mode inside the range gives `S = 0` and the closest approach otherwise happens at
the top speed, which reduces the whole expression to `N_crit / N_max - 1`. That is
the same statement as the speed ceiling, written without dimensions: the usual
fifteen per cent rule, `S >= 0.15`, is exactly `ceiling >= N_max`.
"""
campbell_separation(nearest_critical_rpm, maximum_operating_rpm) =
    nearest_critical_rpm / maximum_operating_rpm - 1.0

"""
What a solved candidate has to satisfy before it is allowed into the comparison.

Three conditions, and all three are read back from the dataset rather than taken
on trust from the run that wrote it, because a sweep resumes from its own file
and a row can outlive the rules it was judged against.

No mode below the top of the operating range: the analytical screen of stage two
asks this of an estimate, and the estimate sits above the finite element value,
so it lets through candidates the computed modes then contradict. Those were
being counted, reported, and ranked anyway. A margin left in the dimension chain,
so the stack still closes at the worst combination of tolerances and not only at
nominal. And an assembly sequence that exists, since a machine that cannot be
built in any order is not a design.

Anything refused here stays in the solved dataset and is kept out of the ranked
one: the funnel has to be able to say how many were refused and by which rule,
which it cannot do if they are absent from both.
"""
const ACCEPTANCE = (
    (column = "speed_ceiling_rpm", name = "resonance in the operating range",
     test = (value, row) -> value >= row["operating_speed_ceiling_rpm"]),
    (column = "chain_margin_mm", name = "dimension chain margin",
     test = (value, _) -> value >= 0.0),
    (column = "assembly_sequence_valid", name = "assembly sequence",
     test = (value, _) -> value == 1.0),
)

"""
Rows of a solved dataset that pass every acceptance condition, with a count of
what each condition refused on its own.

The per-condition counts overlap by design: a row failing two is counted by both,
because what the funnel has to answer is what each rule is doing and not how to
apportion blame between them.
"""
function accepted_rows(data::AbstractMatrix, columns::AbstractDict)
    for rule in ACCEPTANCE
        haskey(columns, rule.column) ||
            error("The dataset has no column $(rule.column) for the acceptance " *
                  "gate; it predates the gate and has to be solved again.")
    end
    refused = Dict(rule.name => 0 for rule in ACCEPTANCE)
    keep = Int[]
    for row in axes(data, 1)
        fields = Dict(name => Float64(data[row, index])
                      for (name, index) in columns if data[row, index] isa Real)
        passed = true
        for rule in ACCEPTANCE
            rule.test(Float64(data[row, columns[rule.column]]), fields) && continue
            refused[rule.name] += 1
            passed = false
        end
        passed && push!(keep, row)
    end
    return (rows = keep, refused = refused)
end

"""
Read the sweep dataset and add what is needed to decide: the nearest critical
speed and its dimensionless separation, the Pareto rank, and the compromise point
of the front. The ranked file is what the explorer receives, so the front is a
filter the reader can pull rather than a claim in a caption.
"""
function write_pareto_dataset(csv_path::AbstractString;
                              objectives = PARETO_OBJECTIVES,
                              output_path::AbstractString = replace(
                                  csv_path, ".csv" => "_ranked.csv",
                              ))
    isfile(csv_path) || error("Sweep dataset not found: $csv_path")
    solved, header = readdlm(csv_path, ',', '\n'; header = true)
    headers = string.(vec(header))
    columns = Dict(name => index for (index, name) in enumerate(headers))
    gate = accepted_rows(solved, columns)
    isempty(gate.rows) &&
        error("The acceptance gate refused every solved candidate: " *
              join(("$name $count" for (name, count) in gate.refused), ", "))
    data = solved[gate.rows, :]
    for (objective, direction, resolution) in objectives
        haskey(columns, objective) ||
            error("The dataset has no column $objective for the Pareto front.")
        direction in (:minimise, :maximise) ||
            error("Unknown Pareto direction $direction for $objective.")
        resolution > 0.0 || error("The resolution of $objective must be positive.")
    end
    values = Matrix{Float64}(undef, size(data, 1), length(objectives))
    for (index, (objective, direction, _)) in pairs(objectives)
        column = Float64.(data[:, columns[objective]])
        # Everything is minimised internally, so an objective to push up enters
        # with its sign reversed.
        values[:, index] = direction === :maximise ? -column : column
    end
    all(isfinite, values) || error("The Pareto objectives contain NaN or Inf.")
    ranks = pareto_ranks(values)

    # The separation is a transform of columns already in the dataset, so it is
    # written here rather than recomputed by a second sweep.
    for name in ("speed_ceiling_rpm", "operating_speed_ceiling_rpm")
        haskey(columns, name) || error("The dataset has no column $name.")
    end
    separation_factor = 1.15
    nearest_critical = separation_factor .*
                       Float64.(data[:, columns["speed_ceiling_rpm"]])
    operating_ceiling = Float64.(data[:, columns["operating_speed_ceiling_rpm"]])
    separations = campbell_separation.(nearest_critical, operating_ceiling)
    resolved = resolved_front(
        values, [resolution for (_, _, resolution) in objectives], separations,
    )
    resolved_flags = zeros(Int, size(data, 1))
    resolved_flags[resolved] .= 1
    compromise = pareto_compromise(values, ranks; tie_break = separations)

    added = ["nearest_critical_speed_rpm", "campbell_separation", "pareto_rank",
             "resolved_front", "pareto_compromise"]
    open(output_path, "w") do io
        println(io, join(vcat(headers, added), ','))
        for row in axes(data, 1)
            println(io, join(vcat(
                [string(data[row, column]) for column in eachindex(headers)],
                [string(nearest_critical[row]), string(separations[row]),
                 string(ranks[row]), string(resolved_flags[row]),
                 string(row == compromise ? 1 : 0)],
            ), ','))
        end
    end
    front = findall(==(1), ranks)
    return (
        path = output_path,
        ranks = ranks,
        solved = size(solved, 1),
        accepted = size(data, 1),
        refused = gate.refused,
        front_size = length(front),
        front_rows = front,
        resolved_rows = resolved,
        resolved_size = length(resolved),
        compromise_row = compromise,
        separations = separations,
        objectives = objectives,
    )
end

"""
The selection funnel of one run, from the combinations the grammar can write to
the architectures nothing else dominates. It is written as a table rather than
drawn, because the numbers are the result: what each screen costs and what it
removes is the argument that a grammar plus a screen explores a space that could
not be explored by modelling every candidate.
"""
function write_selection_funnel(path::AbstractString;
                                combinations::Int,
                                examined::Int,
                                stage_one_passed::Int,
                                stage_two_passed::Int,
                                solved::Int,
                                confirmed::Int,
                                front_size::Int,
                                operating_speed_rpm::Real)
    mkpath(dirname(path))
    stages = [
        (stage = 0, name = "grammar combinations", count = combinations,
         cost = "enumeration", note = "cartesian product of the rule sets"),
        (stage = 0, name = "examined", count = examined,
         cost = "enumeration", note = "walked in random order until the quota was met"),
        (stage = 1, name = "feasible", count = stage_one_passed,
         cost = "analytical",
         note = "chain, kinematics, budget, strength, life, bolting, thermal, fatigue"),
        (stage = 2, name = "clear of the operating range", count = stage_two_passed,
         cost = "analytical",
         note = "no mode inside 0 to $(round(Int, operating_speed_rpm)) rpm, screened"),
        (stage = 3, name = "solved", count = solved,
         cost = "CAD, mesh, finite element", note = "sampled from stage two"),
        (stage = 3, name = "ceiling confirmed", count = confirmed,
         cost = "finite element", note = "computed modes agree with the screen"),
        (stage = 4, name = "non dominated", count = front_size,
         cost = "comparison", note = "Pareto front on transmission, mass, cost, ceiling"),
    ]
    rows = [(
        stage = entry.stage,
        name = entry.name,
        count = entry.count,
        cost = entry.cost,
        note = entry.note,
    ) for entry in stages]
    return write_dataset_csv(path, rows)
end
