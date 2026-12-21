# Space-time exchange clusters from PMR displacements

[Implementation](../cluster.hpp) · [Trajectory lift](../trajectory/README.md) · [Reproduction and results](results.md)

## Usage

From general/ build with make. Append these flags to a finite-temperature job.

    --path-hb --path-cap 16 --path-steps 8 --cluster-hb --cluster-steps 4

The opt-in cluster update shares the temporary times used by the trajectory heat bath. Each --path-every interval on a closed word it performs the requested number of random trajectory updates, then independent random choices of exchange map, then one PMR retrace. --cluster-steps defaults to 1. Open words pass through unchanged. --cluster-global forces a single component as a control. The timed replica ladder is currently incompatible with this option. The ordinary sampler remains available and all these switches default to off except the numerical parameters.

The move preserves expansion order and all event times while redistributing individual events across the system. It also preserves the instantaneous multiset of values within each component type. Use it with updates that can change these invariants. Applicability and effectiveness depend on the operator algebra. The algorithm has no inputs for geometry, special states, ordering wave vectors, plaquettes, or a prescribed cluster size.

## Discovering exchanges

Let p be a coordinate involution preserving component kinds and dimensions. A displacement label t maps to the label with displacement p v_t, if present. The map is involutive because the compiled model has one label per displacement. The amplitude is the sum over all strings of that label. Its modulus need not have any symmetry.

We build a weighted graph counting co-occurrence in the displacement supports, including the number of occurrences of a single coordinate. By default we refine degree colors before searching. In each round a coordinate receives an ID for its previous color and its sorted multiset of (edge weight, neighbor color) pairs. The old color prevents merges, so an unchanged number of colors means the partition is stable. A displacement permutation preserves degrees and the weighted graph. By induction it preserves every refined color. Eliminating candidates with unequal colors thus preserves every valid map. The final displacement check is still necessary.

Refinement runs once during setup and consumes no recursion nodes. It can change the menu and random trajectory at a fixed search budget when the old search truncated. Use `--cluster-no-refine` to reproduce the original degree-only search. Both searches keep the same pinned fallback. Run `sh cluster/check.sh` from general/ after building upmr to test menu equivalence, discovery under a node cap and sampling.

We recursively match a vertex to itself or a compatible vertex, imposing both directions, checking edges to already mapped vertices. The most constrained frontier is preferred by number of mapped neighbors and then displacement degree. Every complete proposal is checked against the full displacement list. Stop at --cluster-limit (128 accepted maps) or --cluster-budget (50000 recursion nodes). A truncated menu is valid because it is independent of the sampled configuration. Search order can affect efficiency.

If no nonidentity full map is found, try same-domain coordinate transpositions, up to the menu limit. An event with no reflected label is pinned, so the incident strands must remain in their current orientation. This extension can work on a rigid graph, though many pins may leave little mobility. If no compatible pair exists the program reports an error. The path heat bath must also have at least one eligible block.

## Detailed balance for one cluster draw

Use the absolute closed-word PMR measure with the parent amplitude cutoff. Conditional times give the joint density

    π(z, Γ, τ) ∝ exp(−∫ E(z(t)) dt) ∏ₖ |D_{tₖ}(z(τₖ⁻))|

with respect to ordered event times and counting measure on root and labels. The simplex integral restores the magnitude of the exponential divided difference. The PMR phase is evaluated after the move.

**1. Hard constraints.** Fix p and event times. On every coordinate pair, consider a binary orientation (original or exchanged) where the two values differ. Equal values require no orientation and can separate two strands. Carry the orientation along unchanged segments, including across the time origin. At an event create a vertex for the choice of original or reflected label. Join to it all unequal incoming pairs in the union of the two labels' displacement and amplitude supports, including Jordan-Wigner dependencies. Every unequal outgoing pair changed by the event inherits its orientation. Unchanged pairs continue. Tightening the joins to include spectators makes this construction conservative.

The unordered pair states at every time, label orbits, and hard joins are unchanged by any permitted flips. In fact each event sees either its original input and displacement or their joint reflection on all relevant sites, so its output is consistent. Each choice is its own inverse. Fixed labels with no attached unequal legs can contribute a redundant binary choice of equal weight, with the same multiplicity in both directions. An unmatched label or a reflected amplitude below the cutoff pins its vertex. For other vertices add the log ratio of reflected to original amplitude modulus to the component's flip log odds. No phase is used in these odds.

**2. Diagonal factors.** Group diagonal terms by the set of coordinate pairs and fixed coordinates on which they depend. Split time only at events moving a member of that set, a rule invariant under reflection. On an interval of length Δ the factor is exp(−Δ E_f). Ignore constant factors. A single active pair contributes a unary log ratio. For more than two active pairs join all their orientations and use the ratio for simultaneous reflection. This restriction is symmetric within each orbit. The global control enforces simultaneous reflection everywhere.

For two active pairs write the log weights relative to the current orientation in the order 00, 10, 01, 11 as 0, h, g, d. Set r=(h+g−d)/2. With bits a,b indicating exchange, the log factor is exactly

    (h−r)a + (g−r)b + r [a ≠ b].

The first two terms are component biases. For the last term the weights for equal and unequal flips are 1 and exp(r). Subtract their common minimum as a free contribution. The nonnegative remainder fixes the relative orientation to the favored parity. Conditional on the present state 00, insert this bond with probability max(0, 1−exp(r)). When restarting from a state with just one pair turned over, r changes sign and the preferred parity changes coordinates with it. Thus the same decomposition in absolute orientations is used in both directions. Equivalently the magnitude of the Ising coupling is |r|/2, independent of the reference. No joins are inferred from a proposed energy decrease alone.

**3. Heat bath.** Given the bonds, each connected component has two possible orientations with log ratio L equal to the sum of its unary log ratios. Select the flipped orientation independently with probability 1/(1+exp(−L)), zero for a pin. There is no exponential sum over components. The algorithm uses union by rank and path compression. Reject the entire redraw to a self-loop if the new root fails the specified sector constraint. Restricting a reversible transition matrix this way leaves each within-sector off-diagonal flow unchanged. Canonical particle number is already preserved by exchanges of fermion coordinates.

For a hard-constraint orbit O and bonds B the two-state decompositions define a joint nonnegative weight W(x,B) with marginal π(x) on O before sector restriction. For two states in O the stationary flow is

    π(x) K(x,y) = Σ_B W(x,B) W(y,B) / Σ_{z in O} W(z,B),

where the denominator belongs inside the sum over B and zero denominators are omitted. This is symmetric. Different hard orbits have zero mutual flow. Restrict sectors as above, then mix over the fixed menu. Each cluster draw and any fixed power of that random mixture satisfy detailed balance. Lifting and marginalizing conditional times preserves reversibility of the cluster-only kernel on PMR words. The implemented ordered composition of path draws and cluster draws preserves the target distribution. Detailed balance of the whole ordered sweep is not required and is not asserted. There is no claim of irreducibility for the cluster kernel alone, or of rapid mixing.

## Cost and diagnostics

The search is bounded explicitly because full enumeration can be exponential. With n coordinates and G stored graph entries, each search node uses O(n + G + n² log(n+1)) work as a conservative bound for frontier and compatibility checks, plus full-label verification at leaves. Compilation stores reflected labels, support lists, diagonal groups and incident lists per accepted map. The map count and node budgets bound different costs.

For one draw let q be the order, F the number of diagonal groups, S the total support and incidence entries scanned including repeats, and A the cost of evaluating amplitudes and diagonal strings. A diagonal interval uses at most five evaluations of its group. There are O(n + q) union-find vertices and O(n + q + F + S) operations. Thus the work is O((n + q + F + S) α(n + q) + A) with α the inverse Ackermann function, plus the root-sector check. Working storage is O(n + q + F) beyond the compiled menu and timed path. For bounded local degree, string size and label multiplicity this is nearly linear in n + q. Long parity strings and dense interactions can raise the cost. Timing lift, trajectory draws, final trace and PMR weight refresh are separate costs.

The log row reports the number of maps, search nodes, draws, components, changed draws, partial draws and sector rejections. Partial means that both flipped and unflipped nontrivial root pairs or event labels were present. The counter does not measure independent samples. Doubles, finite random numbers and the inherited amplitude cutoff limit numerical precision.
