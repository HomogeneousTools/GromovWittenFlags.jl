# Recompute every quantum system of the Fanobase zero-locus catalogue and
# compare it exactly with the released data. See README.md in this directory.
module CatalogueBenchmark

using Distributed, Printf
using JSON, PartialFlagVarieties, GromovWittenFlags
const PFV = PartialFlagVarieties
const GWF = GromovWittenFlags

const COLUMNS = ["label", "slot", "presentation", "status", "construction_seconds",
  "matrix_seconds", "matrix_gc_seconds", "matrix_compile_seconds", "matrix_allocated_gb",
  "check_seconds", "dimension", "max_rss_gb", "worker"]

"""All (label, slot, presentation, quantum record) systems; slot 0 is the primary one."""
function systems(release)
  result = NamedTuple[]
  for file in sort(readdir(joinpath(release, "data")))
    record = JSON.parsefile(joinpath(release, "data", file))
    primary = record["quantum"]
    push!(result, (; label=record["label"], slot=0, quantum=primary))
    extra = joinpath(release, "additional-quantum", file)
    isfile(extra) || continue
    for (k, item) in enumerate(JSON.parsefile(extra))
      push!(result, (; label=record["label"], slot=k, quantum=merge(primary, item)))
    end
  end
  result
end

"""Crude cost proxy, used only to start the largest systems first."""
cost(system) = begin
  m = system.quantum["multiplication"]
  length(m["matrix"])^2 * (1 + count(c -> length(c) > 0, Iterators.flatten(m["matrix"])))
end

"""Worker side: compute one system and compare all stored quantum data."""
function run_case(system, algorithm::Symbol)
  quantum = system.quantum
  presentation = quantum["presentation"]
  row = Dict{String,Any}("label" => system.label, "slot" => system.slot,
    "presentation" => presentation, "worker" => Distributed.myid())
  try
    construction = @elapsed begin
      decoded = PFV.decode_label(presentation)
      X, bundle = if isempty(decoded.summands)
        PFV.PartialFlagVariety(presentation), nothing
      else
        Z = PFV.zero_locus(presentation)
        PFV.ambient_variety(Z), PFV.defining_bundle(Z)
      end
    end
    timing = @timed small_quantum_multiplication(X; bundle, algorithm)
    row["construction_seconds"] = construction
    row["matrix_seconds"] = timing.time
    row["matrix_gc_seconds"] = timing.gctime
    row["matrix_compile_seconds"] = timing.compile_time
    row["matrix_allocated_gb"] = timing.bytes / 1e9
    row["dimension"] = size(timing.value.matrix, 1)
    started = time_ns()
    row["status"] = compare(X, bundle, decoded, timing.value, quantum)
    row["check_seconds"] = (time_ns() - started) / 1e9
  catch exception
    row["status"] =
      "error: " * first(replace(sprint(showerror, exception), r"\s+" => " "), 200)
  end
  row["max_rss_gb"] = Sys.maxrss() / 2^30
  row
end

text(x::Rational) = x.den == 1 ? string(x.num) : string(x.num, "/", x.den)

rational(text) = begin
  parts = split(text, "/")
  if length(parts) == 1
    parse(BigInt, parts[1]) // 1
  else
    parse(BigInt, parts[1]) // parse(BigInt, parts[2])
  end
end

"""Stabilizer-weight orbit coordinates of `julia_quantum.jl`, concatenated over type-A factors."""
function weight_key(data, w, factors)
  omega = collect(GWF.coefficients(data.stabilizer_weight * inv(w)))
  result, offset = Int[], 0
  for factor in factors
    factor.group == 'A' || return nothing
    n = factor.rank + 1
    block = omega[(offset + 1):(offset + n - 1)]
    epsilon = [sum(block[j:end]; init=0) for j in 1:(n - 1)]
    push!(epsilon, 0)
    append!(result, n .* epsilon .- sum(epsilon))
    offset += n - 1
  end
  result
end

"""
Return "ok", or the first stored field that disagrees. Period and spectrum do
not depend on how the ambient factors are ordered; the labeled fields do. If
only labeled fields differ, return `relabeled: <field>`.
"""
function compare(X, bundle, decoded, result, quantum)
  data = GWF._gw_data(X)
  dim, c, weights = GWF._complete_intersection_data(data, bundle)
  codimensions = length.(result.basis)
  period(result.matrix, codimensions, c) == rational.(quantum["regularized_period"]) ||
    return "regularized period"
  spectrum(result.matrix) == spectrum_key(quantum["ambient_spectrum"]) || return "spectrum"
  labeled = labeled_difference(X, data, c, decoded, result, codimensions, quantum)
  labeled === nothing && return "ok"
  # The stored system may list the ambient factors in another order.
  if permuted_match(X, data, dim, c, weights, decoded, result, quantum)
    "ok (factors permuted)"
  else
    "relabeled: " * labeled
  end
end

permutations(v) =
  if length(v) <= 1
    [v]
  else
    [vcat(v[i], p) for i in eachindex(v) for p in permutations(deleteat!(copy(v), i))]
  end

"""
Whether some reordering of the ambient factors turns the result into the stored
system: Novikov variables, degrees, pairing and every matrix coefficient.
The stored basis may be another set of ambient classes spanning the same
quotient; then compare through the change of basis `P = G⁻¹ G_BS`, requiring
`PᵀGP` to be the stored pairing and `P M'_e = M_e P` for every monomial `e`.
"""
function permuted_match(X, data, dim, c, weights, decoded, result, quantum)
  stored = quantum["multiplication"]
  ranks = [f.rank for f in decoded.factors]
  F = length(ranks)
  offsets = cumsum([0; ranks[1:(end - 1)]])
  factor_of(node) = (f=findlast(<(node), offsets); (f, node - offsets[f]))
  marked = collect(PFV.marked_nodes(X))
  mine = [GWF._class_index(data, w) for w in result.basis]
  for order in permutations(collect(1:F))
    new_offsets = zeros(Int, F)
    position = 0
    for f in order
      new_offsets[f] = position
      position += ranks[f]
    end
    relabel(node) = ((f, l)=factor_of(node); new_offsets[f] + l)
    relabeled = relabel.(marked)
    variables = sortperm(relabeled)
    ["y$(n)" for n in relabeled[variables]] == stored["novikov_variables"] || continue
    string.(c[variables]) == stored["anticanonical_degrees"] || continue
    basis = stored["basis"]
    classes = if basis["words"] !== nothing
      back = Dict(relabel(node) => node for node in 1:sum(ranks))
      [
        GWF._class_index(data, data.weyl_group([back[parse(Int, x)] for x in w]))
        for w in basis["words"]
      ]
    else
      starts = cumsum([0; ranks[1:(end - 1)] .+ 1])
      blocks(key) = [key[(starts[f] + 1):(starts[f] + ranks[f] + 1)] for f in 1:F]
      lookup = Dict(
        string.(vcat(blocks(weight_key(data, w, decoded.factors))[order]...)) => k
        for (k, w) in enumerate(data.representatives)
      )
      [get(lookup, key, 0) for key in basis["weight_coordinates"]]
    end
    any(iszero, classes) && continue
    length(classes) == length(mine) || continue
    n = length(mine)
    union = unique(vcat(mine, classes))
    metric, _ = GWF._classical_matrices(data, dim, c, weights; classes=union)
    at(k) = findfirst(==(k), union)
    G = metric[at.(mine), at.(mine)]
    P = G \ metric[at.(mine), at.(classes)]
    stored_metric = [rational(stored["intersection_pairing"][k][l]) for k in 1:n, l in 1:n]
    transpose(P) * G * P == stored_metric || continue
    monomials = Set{String}()
    for k in 1:n, l in 1:n
      union!(monomials, keys(stored["matrix"][k][l]))
      union!(monomials, (join(e[variables], ",") for e in keys(result.matrix[k, l].terms)))
    end
    agree = all(monomials) do e
      exponent = parse.(Int, split(e, ","))
      original = zeros(Int, length(exponent))
      original[variables] .= exponent
      M = [get(result.matrix[k, l].terms, Tuple(original), 0 // 1) for k in 1:n, l in 1:n]
      Mstored = [rational(get(stored["matrix"][k][l], e, "0")) for k in 1:n, l in 1:n]
      P * Mstored == M * P
    end
    agree && return true
  end
  false
end

"""First labeled field (variables, basis, pairing, matrix) that differs, or `nothing`."""
function labeled_difference(X, data, c, decoded, result, codimensions, quantum)
  stored = quantum["multiplication"]
  names = ["y$(node)" for node in PFV.marked_nodes(X)]
  names == stored["novikov_variables"] || return "novikov variables"
  string.(c) == stored["anticanonical_degrees"] || return "anticanonical degrees"
  basis = stored["basis"]
  string.(codimensions) == basis["codimensions"] || return "codimensions"
  if basis["words"] !== nothing
    [string.(Int.(GWF.word(w))) for w in result.basis] == basis["words"] || return "words"
  else
    keys = [weight_key(data, w, decoded.factors) for w in result.basis]
    [string.(k) for k in keys] == basis["weight_coordinates"] || return "weight coordinates"
  end
  [text.(row) for row in eachrow(result.metric)] == stored["intersection_pairing"] ||
    return "intersection pairing"
  for i in axes(result.matrix, 1), j in axes(result.matrix, 2)
    mine = Dict(join(k, ",") => v for (k, v) in result.matrix[i, j].terms)
    theirs = Dict(k => rational(v) for (k, v) in stored["matrix"][i][j])
    mine == theirs || return "matrix entry ($i, $j)"
  end
  nothing
end

"""Regularized quantum period through degree 100 from `D S = M(t) S`, as on the site."""
function period(matrix, codims, c, order=100)
  n = size(matrix, 1)
  Q = Rational{BigInt}
  top = only(findall(==(4), codims))
  powers = [Tuple{Int,Int,Q}[] for _ in 0:5]
  for i in 1:n, j in 1:n, (beta, value) in matrix[i, j].terms
    k = sum(beta .* c)
    k == 1 + codims[j] - codims[i] && 0 <= k <= 5 || error("quantum grading")
    push!(powers[k + 1], (i, j, value))
  end
  apply(entries, vector) = begin
    out = zeros(Q, n)
    for (i, j, value) in entries
      iszero(vector[j]) || (out[i] += value * vector[j])
    end
    out
  end
  states = [zeros(Q, n)]
  states[1][top] = 1
  regularized = Q[1]
  for d in 1:order
    rhs = zeros(Q, n)
    for k in 1:min(5, d)
      rhs .+= apply(powers[k + 1], states[d - k + 1])
    end
    term = rhs ./ d
    state = copy(term)
    for _ in 1:4
      term = apply(powers[1], term) ./ d
      state .+= term
    end
    push!(states, state)
    push!(regularized, state[top] * factorial(big(d)))
  end
  regularized
end

"""Characteristic and minimal polynomials and Jordan sizes of `M(1)`, ascending coefficients."""
function spectrum(matrix)
  Nemo = GWF.Nemo
  A = Nemo.matrix(Nemo.QQ, GWF.evaluate.(matrix))
  R, x = Nemo.polynomial_ring(Nemo.QQ, "x")
  coefficients(f) = [Rational{BigInt}(Nemo.coeff(f, k)) for k in 0:Nemo.degree(f)]
  characteristic = Nemo.charpoly(R, A)
  blocks = Any[]
  for (factor, multiplicity) in Nemo.factor(characteristic)
    F = Nemo.zero_matrix(Nemo.QQ, size(A)...)
    for k in Nemo.degree(factor):-1:0
      F = F * A + Nemo.coeff(factor, k) * Nemo.identity_matrix(Nemo.QQ, size(A, 1))
    end
    ranks = [size(A, 1)]
    power = Nemo.identity_matrix(Nemo.QQ, size(A, 1))
    for _ in 1:multiplicity
      power *= F
      push!(ranks, Nemo.rank(power))
    end
    at_least = [(ranks[k] - ranks[k + 1]) ÷ Nemo.degree(factor) for k in 1:multiplicity]
    sizes = Int[]
    for k in 1:multiplicity
      exact = at_least[k] - (k < multiplicity ? at_least[k + 1] : 0)
      append!(sizes, fill(k, exact))
    end
    push!(blocks, (coefficients(factor), sort(sizes)))
  end
  (coefficients(characteristic), coefficients(Nemo.minpoly(R, A)), sort(blocks))
end

spectrum_key(stored) = (rational.(stored["characteristic_polynomial"]),
  rational.(stored["minimal_polynomial"]),
  sort([
    (rational.(b["factor"]), sort(parse.(Int, b["sizes"]))) for
    b in stored["jordan_blocks"]
  ]))

"""Run all selected systems on `workers` processes, appending one TSV row per system."""
function main(args)
  release, output = args[1], args[2]
  algorithm = Symbol(get(args, 3, "modular"))
  workers = parse(Int, get(args, 4, "4"))
  heap = get(args, 5, "3G")
  filter_text = get(args, 6, "")
  all_systems = sort(systems(release); by=cost, rev=true)
  key(s) = s.label * "/" * string(s.slot)
  if startswith(filter_text, "@")
    chosen = Set(readlines(filter_text[2:end]))
    all_systems = filter(s -> key(s) in chosen, all_systems)
  elseif !isempty(filter_text)
    all_systems = filter(
      s -> occursin(Regex(filter_text), key(s) * "/" * s.quantum["presentation"]),
      all_systems,
    )
  end
  done = Set{Tuple{String,Int}}()
  if isfile(output)
    for line in Iterators.drop(eachline(output), 1)
      fields = split(line, '\t')
      push!(done, (fields[1], parse(Int, fields[2])))
    end
  else
    open(io -> println(io, join(COLUMNS, '\t')), output, "w")
  end
  pending = filter(s -> !((s.label, s.slot) in done), all_systems)
  @printf("%d systems, %d pending, algorithm %s, %d workers\n", length(all_systems),
    length(pending), algorithm, workers)
  project = dirname(Base.active_project())
  ids = addprocs(
    workers;
    exeflags=`--project=$project --threads=1 --heap-size-hint=$heap --startup-file=no`,
  )
  try
    @everywhere ids include($(@__FILE__))
    # Warm each worker on a small system so compilation of the engine itself
    # is not charged to the first catalogue entry it receives.
    warm = only(
      filter(s -> s.quantum["presentation"] == "50.K" && s.slot == 0, systems(release))
    )
    @sync for id in ids
      @async remotecall_fetch(Main.CatalogueBenchmark.run_case, id, warm, algorithm)
    end
    # Compilation is per Dynkin type and per process: hand out all systems of
    # one ambient root system together, largest groups first.
    root_system(s) =
      [(f.group, f.rank) for f in PFV.decode_label(s.quantum["presentation"]).factors]
    groups = collect(
      values(
        Dict(
          k => v for (k, v) in
          [
            (key, filter(s -> root_system(s) == key, pending)) for
            key in unique(root_system.(pending))
          ]
        ),
      ),
    )
    sort!(groups; by=g -> sum(cost, g), rev=true)
    @printf("%d root systems\n", length(groups))
    queue = Channel{Any}(length(groups))
    foreach(g -> put!(queue, g), groups)
    close(queue)
    started = time()
    count = Ref(0)
    lock = ReentrantLock()
    @sync for id in ids
      @async for group in queue, system in group
        row = remotecall_fetch(Main.CatalogueBenchmark.run_case, id, system, algorithm)
        Base.@lock lock begin
          open(output, "a") do io
            println(io, join((format(get(row, c, "")) for c in COLUMNS), '\t'))
          end
          count[] += 1
          row["status"] == "ok" || println("  ", row["label"], "/", row["slot"], " ",
            row["presentation"], ": ", row["status"])
          count[] % 100 == 0 && @printf("%d/%d done after %.0f s\n", count[],
            length(pending), time() - started)
        end
      end
    end
    @printf("finished %d systems in %.1f s wall\n", count[], time() - started)
  finally
    rmprocs(ids)
  end
end

format(x::AbstractFloat) = @sprintf("%.4f", x)
format(x) = string(x)

end

if abspath(PROGRAM_FILE) == @__FILE__
  CatalogueBenchmark.main(ARGS)
end
