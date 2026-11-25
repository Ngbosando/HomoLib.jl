"""
Contributors to the axial closure of the shaft, each as a half tolerance and the
number of times it appears in the chain.

The chain closes on the shaft length: the two inner rings, the collar, the pulley
hub and the spacer have to fit inside it and still leave room for the retention
hardware. Every one of those lengths is made to a tolerance, and the question a
tolerance analysis answers is how much of the shaft has to be reserved for them.
"""
function tolerance_contributors(candidate::AssemblyCandidate)
    return [
        (name = "bearing width", half_tolerance = candidate.bearing_width_tolerance,
         count = 2),
        (name = "machined lengths", half_tolerance = candidate.machined_length_tolerance,
         count = 2),
        (name = "pulley hub", half_tolerance = candidate.pulley_hub_tolerance,
         count = 1),
        (name = "shaft length", half_tolerance = candidate.shaft_length_tolerance,
         count = 1),
    ]
end

"""
Reserve the chain needs, under one of the four usual conventions.

`worst_case` adds the half tolerances. It is the only method that cannot be
violated, and the only one that assumes something impossible: that every part is
at its extreme at once and all in the same direction.

`rss` adds them in quadrature, which is what independent centred normal
deviations do. It assumes each tolerance is three standard deviations of a
process that is centred, and that the contributors are independent.

`bender` is the same quadrature inflated by 1.5, the factor introduced to absorb
what the quadrature ignores: distributions that are not normal, processes that
are not centred, and tool wear that drifts a batch in one direction.

`six_sigma` treats the drift explicitly instead of by a blanket factor. The mean
of every contributor is allowed to sit 1.5 standard deviations off centre in the
direction that consumes margin, and the remaining scatter is added in quadrature.
"""
function tolerance_stack(candidate::AssemblyCandidate; method::Symbol = :worst_case)
    contributors = tolerance_contributors(candidate)
    method === :worst_case &&
        return sum(item.count * item.half_tolerance for item in contributors)
    quadrature = sqrt(sum(item.count * item.half_tolerance^2 for item in contributors))
    method === :rss && return quadrature
    method === :bender && return 1.5quadrature
    if method === :six_sigma
        # A half tolerance is three sigma, so the long term shift of one and a
        # half sigma is half the half tolerance, and it is taken on every
        # contributor in the direction that eats the margin.
        shift = sum(item.count * item.half_tolerance / 2 for item in contributors)
        return shift + quadrature
    end
    error("Unknown tolerance method: $method.")
end

"""
Margin left on the shaft once the stack has taken its reserve, by method.

The nominal closure is the same in every case; what changes is how much of the
shaft the tolerances are held to consume.
"""
function chain_margin(candidate::AssemblyCandidate; method::Symbol = :worst_case)
    functional_length = (
        2candidate.bearing_width +
        candidate.shoulder_width +
        candidate.pulley.hub_length +
        candidate.spacer_length
    )
    required_ends = required_end_lengths(candidate)
    return (
        candidate.shaft_length -
        functional_length -
        required_ends.left -
        required_ends.right -
        tolerance_stack(candidate; method = method)
    )
end

"""
Distribution of the closure by sampling, and the fraction of assemblies that
would not close.

Each contributor is drawn from a normal law whose half tolerance is three
standard deviations. With `shift_sigma` the mean of each one is displaced by that
many standard deviations in a direction drawn at random per assembly, which is
how a batch that drifts with tool wear behaves: within one batch the deviation is
systematic, between batches its sign is not known.

Returned with the sampled margins so a caller can report any quantile rather than
only the mean, and with the defect fraction, which is the number the other three
methods can only bound.
"""
function monte_carlo_chain(candidate::AssemblyCandidate;
                           samples::Int = 200_000,
                           shift_sigma::Float64 = 0.0,
                           seed::Int = 20260817)
    samples > 0 || error("The sample count must be positive.")
    contributors = tolerance_contributors(candidate)
    functional_length = (
        2candidate.bearing_width +
        candidate.shoulder_width +
        candidate.pulley.hub_length +
        candidate.spacer_length
    )
    required_ends = required_end_lengths(candidate)
    available = (
        candidate.shaft_length - functional_length -
        required_ends.left - required_ends.right
    )
    generator = MersenneTwister(seed)
    margins = Vector{Float64}(undef, samples)
    for index in 1:samples
        deviation = 0.0
        for item in contributors
            sigma = item.half_tolerance / 3
            # One drift per contributor and per assembly, sign unknown.
            drift = shift_sigma * sigma * (rand(generator, Bool) ? 1.0 : -1.0)
            for _ in 1:item.count
                deviation += drift + sigma * randn(generator)
            end
        end
        margins[index] = available - abs(deviation)
    end
    return (
        margins = margins,
        mean_margin = mean(margins),
        defect_fraction = count(<(0.0), margins) / samples,
        available = available,
    )
end
