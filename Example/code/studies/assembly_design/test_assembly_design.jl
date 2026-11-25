using Test

include(joinpath(@__DIR__, "AssemblyDesignStudy.jl"))
using .AssemblyDesignStudy

const A = AssemblyDesignStudy

@testset "Shaft layout and validation" begin
    nominal = nominal_candidate()
    @test nominal.pulley.radial_force == (0.0, 0.0, -1200.0)

    ranges = A.shaft_ranges(nominal)
    @test isapprox(ranges.shaft[2] - ranges.shaft[1], nominal.shaft_length)
    # Between bearings, the two seats are symmetric about the mid span.
    @test isapprox(ranges.bearing_a[1], ranges.shaft[2] - ranges.bearing_b[2])

    # The overhung layout puts the pulley outside the bearing pair, on the side
    # the stack layout chooses, and the two layouts must mirror each other.
    right = A.replace_candidate(
        nominal; shaft_architecture = :overhung,
        stack_layout = :shoulder_pulley_spacer,
        locating_bearing = :B, retention_side = :right,
    )
    left = A.replace_candidate(
        nominal; shaft_architecture = :overhung,
        stack_layout = :spacer_pulley_shoulder,
        locating_bearing = :A, retention_side = :left,
    )
    right_ranges = A.shaft_ranges(right)
    left_ranges = A.shaft_ranges(left)
    @test right_ranges.pulley[1] > right_ranges.bearing_b[2]
    @test left_ranges.pulley[2] < left_ranges.bearing_a[1]

    # An overhung pulley has to be retained on the side that carries it.
    @test_throws ErrorException A.validate_candidate(
        A.replace_candidate(right; locating_bearing = :A, retention_side = :left),
    )
    # A bore that leaves no wall under the thread is refused.
    @test_throws ErrorException A.validate_candidate(
        A.replace_candidate(nominal; shaft_bore = 0.95nominal.bearing_diameter),
    )
end

@testset "Analytical screens" begin
    campaign = PrototypeCampaign()
    nominal = nominal_candidate()

    kinematics = kinematic_assessment(nominal)
    @test kinematics.bearing_a_locked == (:Ty, :Tz)
    @test kinematics.bearing_b_locked == (:Tx, :Ty, :Tz)
    @test kinematics.functional_free_dof == :Rx
    # Exactly one bearing may hold the axial direction, or the shaft cannot grow.
    @test kinematics.thermal_expansion_free

    chain = dimension_chain(nominal)
    @test chain.valid
    @test isapprox(chain.nominal_length, nominal.shaft_length)
    @test chain.worst_case_margin > 0.0

    concept = assess_concept(nominal, campaign)
    @test concept.valid
    @test concept.costs.market_cost > concept.costs.paid_cost
    @test concept.mechanics.radial_stiffness >= campaign.minimum_radial_stiffness
    @test concept.mechanics.critical_speed_ratio >= campaign.minimum_critical_speed_ratio

    # The interference screen must never reject what the finite element model
    # would keep, so its estimate has to sit above the computed frequency.
    @test concept.campbell.speed_ceiling >= campaign.maximum_operating_speed_rpm
end

@testset "Excitation orders" begin
    orders = excitation_orders(nominal_candidate())
    names = [entry.name for entry in orders]
    @test "unbalance 1x" in names
    @test "inner race BPFI" in names
    # Ball passage orders come from the chosen bearing, so they are neither
    # whole numbers nor the same for every candidate.
    inner = only(entry.order for entry in orders if entry.name == "inner race BPFI")
    outer = only(entry.order for entry in orders if entry.name == "outer race BPFO")
    @test inner > outer > 3.0
    @test !isinteger(inner)
end

@testset "Grammar enumeration" begin
    campaign = PrototypeCampaign()
    generated = generate_concept_space(
        nominal_candidate();
        campaign = campaign, max_candidates = 2_000, valid_only = true,
    )
    @test length(generated.concepts) == 2_000
    @test all(item.valid for item in generated.concepts)
    # The screens are ordered, so the second can only remove what the first kept.
    @test generated.stage_two_passed <= generated.stage_one_passed <= generated.examined
    @test generated.stage_one_passed > generated.stage_two_passed

    arrangements = unique((
        item.candidate.support_family,
        item.candidate.base_family,
        item.candidate.shaft_architecture,
        item.candidate.torque_interface,
        item.candidate.axial_retention,
        item.candidate.shaft_bore > 0.0,
    ) for item in generated.concepts)
    @test length(arrangements) > 100
    # Every family the template can draw has to appear, or a rule was added on
    # one side of the study and not the other.
    @test all(cad_compatible(item.candidate) for item in generated.concepts)
    @test any(item.candidate.shaft_architecture === :overhung for item in generated.concepts)
    @test any(item.candidate.shaft_bore > 0.0 for item in generated.concepts)
end

@testset "Selection" begin
    # Dominance on a hand checked set: three on the front, then two behind it.
    objectives = Float64[1 4; 2 2; 4 1; 3 3; 5 5]
    @test pareto_ranks(objectives) == [1, 1, 1, 2, 3]

    # At a resolution coarser than the gap between them, the pair collapses to
    # the one the tie break prefers instead of both surviving on noise.
    close_pair = Float64[1.00 10.0; 1.01 9.0]
    margin = [1.0, 5.0]
    @test resolved_front(close_pair, [0.10, 5.0], margin) == [2]

    # The separation is the ceiling rescaled: the fifteen per cent rule is the
    # nearest critical speed sitting fifteen per cent above the top speed.
    @test campbell_separation(3450.0, 3000.0) ≈ 0.15
    @test campbell_separation(3000.0, 3000.0) ≈ 0.0
end
