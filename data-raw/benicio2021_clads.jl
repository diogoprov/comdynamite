# ClaDS2 (Maliet et al. 2019) on the dated best tree of Anura of Portik et al. (2023), with
# PANDA.jl, for the DAMOCLES case study (dev/plano-artigo-damocles.md, step E2, item 3).
# The whole tree is used, not the pool: branch rates from a pruned tree are biased, and the pool
# spans Hyloidea and Microhylidae. Mapping onto the pool trees: data-raw/benicio2021_clads.R.
#
# Environment: PANDA.jl 0.0.8 caps RCall at 0.13, which fails with R >= 4.5 (SET_SYMVALUE). Run
# in a project with a local copy of PANDA whose [compat] allows RCall 0.14 (code unchanged):
#   cp -R ~/.julia/packages/PANDA/<hash> PANDA_local; edit RCall = "0.12, 0.13, 0.14"
#   julia --project=ENV -e 'using Pkg; Pkg.develop(path="PANDA_local"); Pkg.add(name="RCall", version="0.14")'
# Usage: julia --project=ENV data-raw/benicio2021_clads.jl TREE OUT.Rdata F N_RECORD END_IT
# Pilot (2026-12-20, M5 Pro): ~6.9 s per iteration (3 chains) on 5326 tips.
using PANDA, Dates

tree_path, out_path = ARGS[1], ARGS[2]
f = parse(Float64, ARGS[3])        # sampling fraction: tips / described anurans [CONFIRMAR fonte]
n_record = parse(Int, ARGS[4])     # iterations between convergence checks
end_it = parse(Int, ARGS[5])       # hard cap on iterations
stamp() = Dates.format(now(), "yyyy-mm-dd HH:MM:SS") * " (local)"

tree = load_tree(tree_path)
println("🕒 ", stamp(), " tips: ", Int((tree.n_nodes + 1) / 2), "; f = ", f)
out = infer_ClaDS(tree, n_record; f = f, end_it = end_it, goal_gelman = 1.05, print_state = 100)
println("🕒 ", stamp(), " done; gelman = ", out.gelm)
save_ClaDS_in_R(out, out_path * ".tmp")
mv(out_path * ".tmp", out_path; force = true)  # atomic write
println("🕒 ", stamp(), " 💾 ", out_path)
