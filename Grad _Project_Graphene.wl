(* ::Package:: *)

(* ::Title:: *)
(*PHYS 636 Project: Graphene*)


(* ::Subtitle:: *)
(*Figures and plots of the report.*)


(* ::Text:: *)
(*It contains the three project notebooks one after the other:*)
(*  Part 1  (graphene_part1_BZ):    real-space lattice, reciprocal lattice, first Brillouin zone           -> Figures 1, 2*)
(*  Parts 2 and 3  (graphene_part2_bands): neighbour cells, Bloch Hamiltonian, the bands E+-(k) and their plots -> Figures 3, 4, 5*)
(*  Part 4  (graphene_part4_fermi): Fermi surfaces for several chemical potentials, electron count n(mu)  -> Figures 6, 7*)
(*Set exportFigures = True (SETTINGS, below) to also save them as PNG files in figDir.*)


(* ::Section:: *)
(*0. Settings: show figures, and optionally export them*)


ClearAll["Global`*"];

(* ===================== SETTINGS ===================== *)
(* exportFigures = True  : show every figure AND save it as a PNG in figDir
   exportFigures = False : only show the figures here in Mathematica      *)
exportFigures = False;

(* where the PNGs go when exportFigures = True.
   Default: the folder "figs" next to this code's folder.
   To use another folder, replace with e.g.  figDir = "C:/Users/me/Desktop/figs";  *)
figDir = Automatic;

(* Part 4: chemical potentials mu - eps to draw, in units of t (one panel each in Figure 6) *)
muList = {-2.5, -1.5, -1, -0.5, 0, 0.5, 1, 1.5, 2.5};
(* ==================================================== *)

baseDir = If[StringQ[$InputFileName] && $InputFileName =!= "",
   DirectoryName[$InputFileName],
   Quiet@Check[NotebookDirectory[], Directory[]]];
If[figDir === Automatic, figDir = FileNameJoin[{ParentDirectory[baseDir], "figs"}]];

(* show a figure in the notebook; also export it if exportFigures is True *)
showFigure[fig_, fileName_String] := (
   Print[fig];
   If[TrueQ[exportFigures],
    If[! DirectoryQ[figDir], CreateDirectory[figDir, CreateIntermediateDirectories -> True]];
    Export[FileNameJoin[{figDir, fileName}], fig, ImageResolution -> 200];
    Print["saved ", FileNameJoin[{figDir, fileName}]]]);


(* ::Section:: *)
(*PART 1: real-space lattice and first Brillouin zone (Figures 1, 2)*)


ClearAll @@ Complement[Names["Global`*"], {"exportFigures", "figDir", "baseDir", "showFigure", "muList"}];
$Assumptions = a > 0;


(* ::Section:: *)
(*Part 1.1  Real-space lattice*)


(* primitive translation vectors of the triangular Bravais lattice *)
a1 = a {1, 0};
a2 = a/2 {1, Sqrt[3]};

(* two-atom basis C_A1 (A atom) and C_A2 (B atom): the "dumbbell" of Lecture 10 / Assignment 4 Q5a *)
cA1 = {0, 0};
cA2 = a/2 {1, 1/Sqrt[3]};

(* nearest-neighbour vectors C_B1, C_B2, C_B3 from an A atom to its three B neighbours:
   B sits at R + cA2, so the neighbours are cA2, cA2 - a1, cA2 - a2 *)
cB = Simplify[{cA2, cA2 - a1, cA2 - a2}];
bondLengths = Simplify[Sqrt[#.#] & /@ cB];

cellArea = Simplify[Abs[Det[{a1, a2}]]];   (* area of the primitive cell *)

Print["a1 = ", a1, "   a2 = ", a2];
Print["nearest-neighbour vectors C_Bj = ", cB];
Print["bond lengths |delta_j| = ", bondLengths, "   (all equal a/Sqrt[3])"];
Print["primitive-cell area A_cell = ", cellArea];


(* ::Section:: *)
(*Part 1.2  Reciprocal lattice*)


(* put a1, a2 as rows of A; then A . B^T = 2 Pi 1  =>  B^T = 2 Pi A^-1 *)
Amat = {a1, a2};
Bmat = Simplify[2 Pi Transpose[Inverse[Amat]]];   (* rows are b1, b2 *)
{b1, b2} = Bmat;

Print["b1 = ", b1, "   b2 = ", b2];
Print["check a_i . b_j = 2 Pi delta_ij : ", Simplify[Amat . Transpose[Bmat]] == 2 Pi IdentityMatrix[2]];
Print["|b1| = ", Simplify[Sqrt[b1.b1]], "   |b2| = ", Simplify[Sqrt[b2.b2]],
  "   angle(b1,b2) = ", Simplify[ArcCos[b1.b2/Sqrt[(b1.b1) (b2.b2)]]]/Degree, " deg"];


(* ::Section:: *)
(*Part 1.3  First Brillouin zone = Wigner-Seitz cell of the reciprocal lattice*)


(* ::Text:: *)
(*A point k is inside the first BZ if it is closer to G = 0 than to any other G,*)
(*i.e.  |k| <= |k - G|  for all G   <=>   k . G <= |G|^2 / 2   (Bragg / Laue planes, Lectures 12 and 14).*)
(*The boundaries are the perpendicular bisectors  k . G = |G|^2 / 2  of the shortest G.*)


(* reciprocal lattice vectors G = m b1 + n b2 , excluding G = 0 *)
Glist = DeleteCases[Flatten[Table[m b1 + n b2, {m, -3, 3}, {n, -3, 3}], 1], {0, 0}];

(* shortest G: these are the only ones whose bisectors touch the zone *)
G2min = Min[Simplify[#.#] & /@ Glist /. a -> 1];
Gshell = Select[Glist, Simplify[(#.# /. a -> 1) == G2min] &];
(* put the G vectors in order of their polar angle around Gamma *)
Gshell = SortBy[Gshell, ArcTan @@ N[# /. a -> 1] &];
Print["number of shortest G: ", Length[Gshell], "  ->  ", Gshell];
Print["|G_min| = ", Simplify[Sqrt[First[Gshell].First[Gshell]]]];

(* the boundary lines (Bragg lines) *)
k = {kx, ky};
braggLines = (k . # == Simplify[#.#/2]) & /@ Gshell;
Print["Bragg lines bounding the zone:"];
Print[TableForm[Simplify[braggLines]]];

(* inside-the-zone test against ALL G in Glist (not only the shortest) *)
insideBZ[p_] := AllTrue[Glist, N[(p.# - #.#/2) /. a -> 1] <= 10^-9 &];

(* corners = intersections of two Bragg lines that are inside (or on) the zone *)
pairs = Subsets[Gshell, {2}];
cands = DeleteDuplicates@Simplify[
     Table[
      If[Simplify[Det[{p[[1]], p[[2]]}]] === 0, Nothing,
       k /. First@Solve[{k . p[[1]] == p[[1]].p[[1]]/2, k . p[[2]] == p[[2]].p[[2]]/2}, k]],
      {p, pairs}]];
corners = Select[cands, insideBZ];
corners = SortBy[corners, ArcTan @@ N[# /. a -> 1] &];
(* start the list at the corner on the +kx axis, then go counter-clockwise *)
With[{xs = N[corners[[All, 1]] /. a -> 1]},
  corners = RotateLeft[corners, First[First[Position[xs, Max[xs]]]] - 1]];
Print["number of corners: ", Length[corners]];
Print["corners (in units of 2 Pi/a): ", Simplify[corners/(2 Pi/a)]];

(* midpoints of the edges = G/2 for the shortest G (the M points) *)
Mpoints = Gshell/2;
Print["edge midpoints M (units of 2 Pi/a): ", Simplify[Mpoints/(2 Pi/a)]];

(* distances from Gamma *)
Print["|Gamma K| = ", Simplify[Sqrt[corners[[1]].corners[[1]]]],
  "   |Gamma M| = ", Simplify[Sqrt[Mpoints[[1]].Mpoints[[1]]]]];

(* area of the hexagon (shoelace formula) vs (2 Pi)^2 / A_cell *)
shoelace[pts_] := Abs[Total[Table[Det[{pts[[i]], pts[[Mod[i, Length[pts]] + 1]]}], {i, Length[pts]}]]]/2;
areaBZ = Simplify[shoelace[corners]];
Print["area of BZ = ", areaBZ, "   (2 Pi)^2/A_cell = ", Simplify[(2 Pi)^2/cellArea],
  "   equal? ", Simplify[areaBZ == (2 Pi)^2/cellArea]];


(* ::Section:: *)
(*Part 1.4  Which corners are really different? *)


(* two corners are the same point of k-space if they differ by a G:
   solve  K_i - K_j = n1 b1 + n2 b2  and ask whether n1, n2 are integers *)
equivalentQ[p_, q_] := With[{n = N[LinearSolve[Transpose[Bmat], p - q] /. a -> 1]},
   Max[Abs[n - Round[n]]] < 10^-9];
classes = Gather[corners, equivalentQ];
Print["corners fall into ", Length[classes], " classes (K and K'):"];
Print["  K  : ", Simplify[classes[[1]]/(2 Pi/a)], " (units of 2 Pi/a)"];
Print["  K' : ", Simplify[classes[[2]]/(2 Pi/a)], " (units of 2 Pi/a)"];
Kpt = First[classes[[1]]];
Kppt = First[classes[[2]]];


(* ::Section:: *)
(*Part 1.5  Figures (a = 1 for plotting)*)


num[v_] := N[v /. a -> 1];
lbl[e_, sz_ : 15] := Style[e, sz, FontFamily -> "Times"];
bold[s_] := Style[s, Bold];
frac[p_, q_] := TraditionalForm[HoldForm[p/q]];

(* ---------- Figure 1: real-space honeycomb ---------- *)
Rlist = num[Flatten[Table[m a1 + n a2, {m, -4, 4}, {n, -4, 4}], 1]];
win = {{-2.3, 2.3}, {-1.9, 1.9}};
inWin[p_] := win[[1, 1]] - 0.3 <= p[[1]] <= win[[1, 2]] + 0.3 && win[[2, 1]] - 0.3 <= p[[2]] <= win[[2, 2]] + 0.3;
Asites = Select[Rlist, inWin];
Bsites = Select[(# + num[cA2]) & /@ Rlist, inWin];
bonds = Flatten[Table[Line[{R, R + num[d]}], {R, Asites}, {d, cB}], 1];
cellPoly = num[{{0, 0}, a1, a1 + a2, a2}];

cellStyle = Directive[Opacity[0.2], Blue];   (* same colour in the plot and in the legend *)

fig1Plot = Graphics[{
    {cellStyle, Polygon[cellPoly]},
    {Gray, Thickness[0.004], bonds},
    {Black, PointSize[0.022], Point[Asites]},
    {Darker[Cyan], PointSize[0.022], Point[Bsites]},
    {Red, Thickness[0.006], Arrowheads[0.04], Arrow[{{0, 0}, num[a1]}], Arrow[{{0, 0}, num[a2]}]},
    Text[lbl[Style[Subscript[bold["a"], 1], Red]], num[a1]/2, {0, 1.6}],
    Text[lbl[Style[Subscript[bold["a"], 2], Red]], num[a2]/2, {1.6, -0.4}],
    {Darker[Green], Thickness[0.005], Arrowheads[0.035], Arrow[{{0, 0}, num[#]}] & /@ cB},
    Text[lbl[Style[Subscript[bold["C"], "B1"], Darker[Green]]], num[cB[[1]]], {-1.5, -0.6}],
    Text[lbl[Style[Subscript[bold["C"], "B2"], Darker[Green]]], num[cB[[2]]], {1.4, -0.8}],
    Text[lbl[Style[Subscript[bold["C"], "B3"], Darker[Green]]], num[cB[[3]]], {-1.6, 0}],
    Inset[Framed[Column[{
        lbl[Row[{"|", Subscript[bold["a"], 1], "| = |", Subscript[bold["a"], 2], "| = a  (lattice constant)"}], 12],
        lbl[Row[{"|", Subscript[bold["C"], "Bj"], "| = a/\[Sqrt]3  (C\[Dash]C bond)"}], 12]}],
       Background -> White, FrameStyle -> LightGray], Scaled[{0.02, 0.02}], {Left, Bottom}]
    },
   PlotRange -> win, Frame -> True, AspectRatio -> Automatic,
   FrameLabel -> {lbl["x  (units of a)"], lbl["y  (units of a)"]},
   PlotLabel -> lbl["Graphene: triangular lattice + 2-atom basis", 14],
   ImageSize -> 620];

(* key: only the primitive cell is a colour swatch; atoms and vectors are shown as they appear in the plot *)
fig1 = Legended[fig1Plot, {
    Placed[PointLegend[{Black, Darker[Cyan]}, {lbl["A atoms", 13], lbl["B atoms", 13]},
      LegendMarkers -> Graphics[Disk[]], LegendMarkerSize -> 10], Right],
    Placed[LineLegend[{Directive[Red, AbsoluteThickness[2.5]], Directive[Darker[Green], AbsoluteThickness[2.5]], Directive[Gray, AbsoluteThickness[1.5]]},
      {lbl[Row[{"primitive vectors ", Subscript[bold["a"], 1], ", ", Subscript[bold["a"], 2]}], 13],
       lbl[Row[{"nearest-neighbour vectors ", Subscript[bold["C"], "Bj"]}], 13],
       lbl["C\[Dash]C bonds", 13]},
      LegendMarkerSize -> {28, 12}], Right],
    Placed[SwatchLegend[{cellStyle}, {lbl[Row[{"primitive cell, area (\[Sqrt]3/2) ", Superscript["a", 2]}], 13]}, LegendMarkerSize -> 16], Right]}];

showFigure[fig1, "p1_real_space_lattice.png"];


(* ---------- Figure 2: reciprocal lattice and first BZ ---------- *)
u[v_] := N[(v /. a -> 1)/(2 Pi)];   (* k in units of 2 Pi/a *)
hex = u /@ corners;
Gpts = Select[u /@ Prepend[Glist, {0, 0}], Norm[#] < 1.9 &];
copies = Table[Line[Append[(# + u[G]) & /@ hex, First[hex] + u[G]]], {G, Gshell}];
bisectors = Table[With[{g = u[G]}, InfiniteLine[g/2, {-g[[2]], g[[1]]}]], {G, Gshell}];
cornerLabel[p_] := Text[lbl[If[MemberQ[classes[[1]], p], "K", "K\[Prime]"], 16], u[p], -1.9 Normalize[u[p]]];

bzStyle = Directive[Opacity[0.15], Orange];   (* same style in the plot and in the legend *)
braggStyle = Directive[Dashed, GrayLevel[0.65], Thickness[0.002]];

fig2Plot = Graphics[{
    {braggStyle, bisectors},
    {Gray, Thickness[0.003], copies},
    {bzStyle, Polygon[hex]},
    {Darker[Orange], Thickness[0.006], Line[Append[hex, First[hex]]]},
    {Red, PointSize[0.018], Point[Gpts]},
    {Purple, Thickness[0.005], Arrowheads[0.035], Arrow[{{0, 0}, u[b1]}], Arrow[{{0, 0}, u[b2]}]},
    Text[lbl[Style[Subscript[bold["b"], 1], Purple]], u[b1], {-1.5, 1}],
    Text[lbl[Style[Subscript[bold["b"], 2], Purple]], u[b2], {-2, -0.3}],
    {Black, PointSize[0.02], Point[{0, 0}]}, Text[lbl["\[CapitalGamma]", 16], {0, 0}, {1.6, 1.4}],
    {Blue, PointSize[0.02], Point[hex]}, cornerLabel /@ corners,
    {Darker[Green], PointSize[0.017], Point[u /@ Mpoints]},
    Text[lbl[Style["M", Darker[Green]], 15], u[#], -2.2 Normalize[u[#]]] & /@ Mpoints,
    Text[lbl[Row[{"(", frac[2, 3], ", 0)"}], 12], u[corners[[1]]], {1.3, 1.5}],
    Text[lbl[Row[{"(", frac[1, 3], ", ", frac[1, Sqrt[3]], ")"}], 12], u[corners[[2]]], {1.1, 1.6}]
    },
   PlotRange -> {{-1.3, 1.3}, {-1.3, 1.3}}, Frame -> True, AspectRatio -> Automatic,
   FrameLabel -> {lbl[Row[{Subscript["k", "x"], "  (units of 2\[Pi]/a)"}]], lbl[Row[{Subscript["k", "y"], "  (units of 2\[Pi]/a)"}]]},
   FrameTicks -> {{N[{-1, -1/Sqrt[3], 0, 1/Sqrt[3], 1}], None}, {N[{-1, -2/3, -1/3, 0, 1/3, 2/3, 1}], None}},
   PlotLabel -> lbl["Reciprocal lattice and first Brillouin zone (orange) of graphene", 14],
   ImageSize -> 650];

(* key: only the first BZ is a colour swatch; points and lines are shown as they appear in the plot *)
fig2 = Legended[fig2Plot, {
    Placed[PointLegend[{Red, Black, Blue, Darker[Green]},
      {lbl["reciprocal lattice points G", 13], lbl["\[CapitalGamma] (zone centre)", 13],
       lbl["corners K, K\[Prime]", 13], lbl["edge midpoints M", 13]},
      LegendMarkers -> Graphics[Disk[]], LegendMarkerSize -> 9], Right],
    Placed[LineLegend[{Directive[Purple, AbsoluteThickness[2.5]], Directive[Gray, AbsoluteThickness[1.5]], Directive[Dashed, GrayLevel[0.65], AbsoluteThickness[1.2]]},
      {lbl[Row[{"reciprocal primitive vectors ", Subscript[bold["b"], 1], ", ", Subscript[bold["b"], 2]}], 13],
       lbl["neighbouring zones (shifted by G)", 13],
       lbl["Bragg lines k\[CenterDot]G = |G|\262/2", 13]},
      LegendMarkerSize -> {28, 12}], Right],
    Placed[SwatchLegend[{bzStyle}, {lbl["first Brillouin zone", 13]}, LegendMarkerSize -> 16], Right]}];

showFigure[fig2, "p1_first_BZ.png"];


(* ::Section:: *)
(*PARTS 2 AND 3: band structure and its plots (Figures 3 to 5)*)


ClearAll @@ Complement[Names["Global`*"], {"exportFigures", "figDir", "baseDir", "showFigure", "muList"}];
$Assumptions = a > 0 && t > 0 && Element[{kx, ky}, Reals];


(* ::Section:: *)
(*Part 2.1  Lattice from Part 1*)


(* primitive vectors of the triangular lattice and the two-atom basis (same as Part 1) *)
a1 = a {1, 0};
a2 = a/2 {1, Sqrt[3]};
cA1 = {0, 0};             (* A atom *)
cA2 = a/2 {1, 1/Sqrt[3]}; (* B atom *)

(* nearest-neighbour vectors from an A atom to its three B neighbours *)
cB = Simplify[{cA2, cA2 - a1, cA2 - a2}];

(* reciprocal primitive vectors, a_i . b_j = 2 Pi delta_ij *)
{b1, b2} = Simplify[2 Pi Transpose[Inverse[{a1, a2}]]];

Print["C_Bj = ", cB, "    |C_Bj| = ", Simplify[Sqrt[#.#] & /@ cB]];
Print["b1 = ", b1, "   b2 = ", b2];


(* ::Section:: *)
(*Part 2.2  Real-space nearest-neighbour hopping*)


dCell = Simplify[# - cA2 & /@ cB];   (* cell shifts {0, -a1, -a2} *)
Print["cell shifts of the B neighbours of A in cell R: ", dCell];

(* check that every shift is a lattice vector m a1 + n a2 with integer m, n *)
Print["(m, n) of each shift: ", Simplify[LinearSolve[Transpose[{a1, a2}], #]] & /@ dCell];


kvec = {kx, ky};

(* zeroQ: is a k-dependent expression identically zero? tried symbolically, then at 20 random k points *)
zeroQ[expr_] := TrueQ[Simplify[TrigExpand[expr]] == 0] ||
   Module[{pts = RandomReal[{-5, 5}, {20, 2}]},
    Max[Abs[N[expr /. {a -> 1, kx -> #[[1]], ky -> #[[2]]}] & /@ pts]] < 10^-10];


(* structure factor f(k) = sum over the three neighbours of Exp[I k . d_j] *)
f[k_] := Total[Exp[I k.#] & /@ dCell];
fk = f[kvec];
Print["f(k) = ", fk];

(* the 2x2 Bloch Hamiltonian in the (A, B) basis *)
Hk = {{eps, -t fk}, {-t ComplexExpand[Conjugate[fk]], eps}};
Print["H(k) = ", MatrixForm[Hk]];

(* Hermiticity check *)
Print["H is Hermitian: ", And @@ (zeroQ /@ Flatten[ComplexExpand[Hk - ConjugateTranspose[Hk]] /. {eps -> 0.3, t -> 1.}])];


(* ::Section:: *)
(*Part 2.3  Band structure E(k)*)


(* |f(k)|^2 written with cosines *)
absf2 = Simplify[ComplexExpand[fk Conjugate[fk]]];
Print["|f(k)|^2 = ", absf2];

(* closed form used in the report *)
absf2Closed = 3 + 2 Cos[kx a] + 4 Cos[kx a/2] Cos[Sqrt[3] ky a/2];
Print["equals 3 + 2 cos(kx a) + 4 cos(kx a/2) cos(Sqrt[3] ky a/2): ",
  zeroQ[absf2 - absf2Closed]];

(* eigenvalues of H(k): the two bands *)
bands = Simplify[Eigenvalues[Hk]];
Print["eigenvalues from the 2x2 matrix: ", bands];

(* the two bands in closed form, energies measured from eps, in units of t *)
Eplus[kx_, ky_] := Sqrt[3 + 2 Cos[kx] + 4 Cos[kx/2] Cos[Sqrt[3] ky/2]];  (* a = 1, t = 1, eps = 0 *)
Eminus[kx_, ky_] := -Eplus[kx, ky];

(* numerical cross-check: diagonalise H(k) at random k and compare with +- t|f(k)| *)
SeedRandom[1];
maxErr = Max[Table[
    With[{kk = RandomReal[{-5, 5}, 2]},
     Abs[Sort[Re[Eigenvalues[N[Hk /. {kx -> kk[[1]], ky -> kk[[2]], a -> 1, t -> 1, eps -> 0}]]]]
       - {Eminus @@ kk, Eplus @@ kk}]], {20}]];
Print["max |numerical eigenvalue - formula| over 20 random k: ", maxErr];


(* ::Section:: *)
(*Part 2.4  Energies at the high-symmetry points*)


Gam = {0, 0};
Kpt = 2 Pi/a {2/3, 0};               (* a K corner (class K of Part 1) *)
Kppt = 2 Pi/a {1/3, 1/Sqrt[3]};      (* a K' corner *)
Mpt = 2 Pi/a {1/2, 1/(2 Sqrt[3])};   (* midpoint of the edge between them *)

hsTable = Table[{p[[1]], Simplify[Sqrt[absf2 /. Thread[{kx, ky} -> p[[2]]]]]},
   {p, {{"Gamma", Gam}, {"K", Kpt}, {"K'", Kppt}, {"M", Mpt}}}];
Print[TableForm[{#[[1]], Row[{"E = eps \[PlusMinus] ", #[[2]], " t"}]} & /@ hsTable,
   TableHeadings -> {None, {"point", "E+-"}}]];

(* the bands touch at K and K' (|f| = 0): the Dirac points *)
Print["bandwidth of each band (Gamma to K): ", (hsTable[[1, 2]] - hsTable[[2, 2]]), " t;   total width ", 2 hsTable[[1, 2]], " t"];

(* E+(k) is periodic in the reciprocal lattice: check E(k + b1) = E(k) and E(k + b2) = E(k) *)
Print["periodic under k -> k + b1, k + b2: ",
  zeroQ[(absf2 /. Thread[{kx, ky} -> kvec + b1]) - absf2] && zeroQ[(absf2 /. Thread[{kx, ky} -> kvec + b2]) - absf2]];


(* ::Section:: *)
(*Part 2.5  Figures: neighbour cells, and the band structure in the first Brillouin zone*)


(* helpers: k in units of 2 Pi/a, so a 2 Pi/a k-component is 2 Pi u *)
num[v_] := N[v /. a -> 1];
u[v_] := N[(v /. a -> 1)/(2 Pi)];
lbl[e_] := lbl[e, 15];
lbl[e_, sz_] := Style[e, sz, FontFamily -> "Times"];
bold[s_] := Style[s, Bold];

E2pi[{x_, y_}] := Eplus[2 Pi x, 2 Pi y];   (* E+ with k given in units of 2 Pi/a *)

(* first BZ in units of 2 Pi/a: |ky| <= 1/Sqrt[3], |kx +- ky/Sqrt[3]| <= 2/3 (Part 1) *)
inBZ[x_, y_] := Abs[y] <= 1/Sqrt[3] && Abs[x + y/Sqrt[3]] <= 2/3 && Abs[x - y/Sqrt[3]] <= 2/3;
hex = N[Table[2/3 {Cos[j Pi/3], Sin[j Pi/3]}, {j, 0, 6}]];   (* corners K, K', ... *)
uK = u[Kpt]; uM = u[Mpt]; uG = {0., 0.};


(* ::Text:: *)
(*Figure 3: which primitive cells hold the nearest neighbours. (a) The A atom of cell R and its B neighbours in cells R, R - a1, R - a2. (b) The B atom of cell R and its A neighbours in cells R, R + a1, R + a2.*)


na1 = num[a1]; na2 = num[a2]; ncA2 = num[cA2]; ncB = num /@ cB;
cellCorners[R_] := {R, R + na1, R + na1 + na2, R + na2, R};
cellColours = {RGBColor[0.55, 0.7, 1], RGBColor[1, 0.75, 0.45], RGBColor[0.6, 0.9, 0.55]};
cellStyleN[i_] := Directive[Opacity[0.35], cellColours[[i]]];

(* faint honeycomb in the background *)
bgBonds[{{x0_, x1_}, {y0_, y1_}}] := Module[{Rs},
   Rs = Select[Flatten[Table[m na1 + n na2, {m, -4, 4}, {n, -4, 4}], 1], x0 - 1 <= #[[1]] <= x1 + 1 && y0 - 1 <= #[[2]] <= y1 + 1 &];
   {GrayLevel[0.75], AbsoluteThickness[1], Table[Line[{Rs[[i]], Rs[[i]] + ncB[[j]]}], {i, Length[Rs]}, {j, 3}]}];

atom[c_, col_] := {col, Disk[c, 0.055], Black, AbsoluteThickness[1.2], Circle[c, 0.055]};

cellPanel[shifts_, cellNames_, centre_, centreIsA_, arrowsTo_, arrowNames_, title_, win_] := Graphics[{
    bgBonds[win],
    (* shaded cells with their outlines and names *)
    Table[{cellStyleN[i], Polygon[cellCorners[shifts[[i]]]],
      Darker[cellColours[[i]], 0.4], AbsoluteThickness[2], Line[cellCorners[shifts[[i]]]],
      Text[lbl[cellNames[[i]], 15], shifts[[i]] + 0.62 na1 + 0.62 na2]}, {i, Length[shifts]}],
    (* the A and B atoms of every drawn cell *)
    Table[{atom[shifts[[i]], Black], atom[shifts[[i]] + ncA2, Darker[Cyan]]}, {i, Length[shifts]}],
    (* nearest-neighbour vectors from the central atom *)
    {Darker[Green], AbsoluteThickness[2.5], Arrowheads[0.035],
     Table[Arrow[{centre, centre + 0.86 (arrowsTo[[j]] - centre)}], {j, Length[arrowsTo]}]},
    Table[Text[lbl[Style[arrowNames[[j]], Darker[Green]], 14], centre + 0.55 (arrowsTo[[j]] - centre), {1.3, -1.2}], {j, Length[arrowsTo]}],
    {Red, PointSize[0.03], Point[centre]},
    (* name of the central atom, put in an empty corner next to it *)
    If[centreIsA, Text[lbl["A in cell R", 14], centre + {-0.08, -0.08}, {1, 1}], Text[lbl["B in cell R", 14], centre + {0.08, 0.06}, {-1, -1}]]},
   PlotRange -> win, AspectRatio -> Automatic, ImageSize -> 430, Frame -> True, FrameTicks -> None,
   FrameStyle -> GrayLevel[0.6], PlotLabel -> lbl[title, 15]];

panelA = cellPanel[{{0, 0}, -na1, -na2}, {"cell R", Row[{"cell R \[Minus] ", Subscript[bold["a"], 1]}], Row[{"cell R \[Minus] ", Subscript[bold["a"], 2]}]},
   {0., 0.}, True, ncB, Table[Subscript[bold["C"], "B" <> ToString[j]], {j, 3}],
   Row[{"(a) A atom of cell R: B neighbours\nin cells R, R \[Minus] ", Subscript[bold["a"], 1], ", R \[Minus] ", Subscript[bold["a"], 2]}], {{-1.35, 1.75}, {-1.05, 1.0}}];
panelB = cellPanel[{{0, 0}, na1, na2}, {"cell R", Row[{"cell R + ", Subscript[bold["a"], 1]}], Row[{"cell R + ", Subscript[bold["a"], 2]}]},
   ncA2, False, {ncA2 - ncB[[1]], ncA2 - ncB[[2]], ncA2 - ncB[[3]]}, Table[Row[{"\[Minus]", Subscript[bold["C"], "B" <> ToString[j]]}], {j, 3}],
   Row[{"(b) B atom of cell R: A neighbours\nin cells R, R + ", Subscript[bold["a"], 1], ", R + ", Subscript[bold["a"], 2]}], {{-0.35, 2.4}, {-0.35, 1.95}}];

fig3 = Legended[GraphicsRow[{panelA, panelB}, Spacings -> 20, ImageSize -> 900], {
    Placed[PointLegend[{Black, Darker[Cyan], Red}, {lbl["A atoms", 13], lbl["B atoms", 13], lbl["atom whose neighbours are shown", 13]},
      LegendMarkers -> Graphics[Disk[]], LegendMarkerSize -> 10], Below],
    Placed[LineLegend[{Directive[Darker[Green], AbsoluteThickness[2.5]], Directive[GrayLevel[0.75], AbsoluteThickness[1]]},
      {lbl["nearest-neighbour vectors", 13], lbl["C\[Dash]C bonds", 13]}, LegendMarkerSize -> {28, 12}], Below],
    Placed[SwatchLegend[cellStyleN /@ {1, 2, 3}, {lbl["cell R", 13], lbl[Row[{"cell shifted by \[PlusMinus]", Subscript[bold["a"], 1]}], 13], lbl[Row[{"cell shifted by \[PlusMinus]", Subscript[bold["a"], 2]}], 13]},
      LegendMarkerSize -> 16], Below]}];

showFigure[fig3, "p2_neighbour_cells.png"];


(* ::Text:: *)
(*Figure 4: both bands over the first Brillouin zone (3D).*)


upperStyle = Directive[Opacity[0.85], RGBColor[0.85, 0.35, 0.25]];
lowerStyle = Directive[Opacity[0.85], RGBColor[0.25, 0.45, 0.85]];

fig4Plot = Show[
   Plot3D[{E2pi[{x, y}], -E2pi[{x, y}]}, {x, -0.7, 0.7}, {y, -0.62, 0.62},
    RegionFunction -> Function[{x, y, z}, inBZ[x, y]],
    PlotStyle -> {upperStyle, lowerStyle}, Mesh -> 10, MeshStyle -> Opacity[0.25],
    PlotPoints -> 60, MaxRecursion -> 2, BoundaryStyle -> Black,
    PlotRange -> {All, All, {-3.2, 3.2}}, BoxRatios -> {1, 1, 0.9},
    AxesLabel -> {lbl[Row[{Subscript["k", "x"], " (2\[Pi]/a)"}], 13], lbl[Row[{Subscript["k", "y"], " (2\[Pi]/a)"}], 13], lbl["E / t", 13]},
    ViewPoint -> {2.2, -2.0, 1.1}, ImageSize -> 620,
    PlotLabel -> lbl["Graphene tight-binding bands over the first Brillouin zone", 14]],
   (* BZ outline on the E = 0 plane, Dirac points, Gamma *)
   Graphics3D[{
     {Darker[Orange], Thickness[0.004], Line[Append[#, 0.] & /@ hex]},
     {Black, PointSize[0.018], Point[{0, 0, 3}], Point[{0, 0, -3}]},
     {Blue, PointSize[0.018], Point[Append[#, 0.] & /@ Most[hex]]},
     {Darker[Green], PointSize[0.016], Point[{uM[[1]], uM[[2]], 1.}], Point[{uM[[1]], uM[[2]], -1.}]},
     Text[lbl["\[CapitalGamma]", 15], {0, 0, 3.35}], Text[lbl["\[CapitalGamma]", 15], {0, 0, -3.35}],
     Text[lbl[Style["K", Blue], 15], {0.78, 0, 0}], Text[lbl[Style["K\[Prime]", Blue], 15], {0.39, 0.66, 0}],
     Text[lbl[Style["M", Darker[Green]], 15], {uM[[1]], uM[[2]], 1.35}]}]];

fig4 = Legended[fig4Plot, {
    Placed[SwatchLegend[{upperStyle, lowerStyle},
      {lbl[Row[{"upper band ", Subscript["E", "+"], " = +t |f(k)|"}], 13], lbl[Row[{"lower band ", Subscript["E", "-"], " = \[Minus]t |f(k)|"}], 13]},
      LegendMarkerSize -> 16], Right],
    Placed[PointLegend[{Black, Blue, Darker[Green]},
      {lbl["\[CapitalGamma]: E = \[PlusMinus]3t", 13], lbl["K, K\[Prime] (Dirac points): E = 0", 13], lbl["M: E = \[PlusMinus]t", 13]},
      LegendMarkers -> Graphics[Disk[]], LegendMarkerSize -> 9], Right],
    Placed[LineLegend[{Directive[Darker[Orange], AbsoluteThickness[2]]}, {lbl["first Brillouin zone edge (at E = 0)", 13]},
      LegendMarkerSize -> {28, 12}], Right]}];

showFigure[fig4, "p3_bands_3D.png"];


(* ::Text:: *)
(*Figure 5: the bands along the high-symmetry path Gamma -> K -> M -> Gamma.*)


pathPts = {uG, uK, uM, uG};
segLen = Norm /@ Differences[pathPts];          (* 2/3, 1/3, 1/Sqrt[3] in units of 2 Pi/a *)
ticks = Prepend[Accumulate[segLen], 0.];        (* positions of Gamma, K, M, Gamma on the path *)
Print["segment lengths (2 Pi/a): GK = ", segLen[[1]], ", KM = ", segLen[[2]], ", MG = ", segLen[[3]]];

(* point on the path at distance s from the start *)
kOnPath[s_] := Module[{i = Min[Max[1, LengthWhile[ticks, # <= s &]], 3]},
   pathPts[[i]] + (s - ticks[[i]]) Normalize[pathPts[[i + 1]] - pathPts[[i]]]];

fig5Plot = Plot[{E2pi[kOnPath[s]], -E2pi[kOnPath[s]]}, {s, 0, Last[ticks]},
   PlotStyle -> {Directive[RGBColor[0.85, 0.35, 0.25], AbsoluteThickness[2.5]], Directive[RGBColor[0.25, 0.45, 0.85], AbsoluteThickness[2.5]]},
   PlotPoints -> 200, PlotRange -> {-3.3, 3.3}, Frame -> True,
   FrameTicks -> {{Automatic, None}, {Transpose[{ticks, lbl /@ {"\[CapitalGamma]", "K", "M", "\[CapitalGamma]"}}], None}},
   GridLines -> {ticks, None}, GridLinesStyle -> Directive[Gray, Thin],
   Epilog -> {
     {Dashed, Gray, Line[{{0, 0}, {Last[ticks], 0}}]},
     {Black, PointSize[0.016], Point[{{ticks[[2]], 0}}]},
     Text[lbl["Dirac point", 12], {ticks[[2]], 0}, {-1.1, -1.4}],
     Text[lbl["3t", 12], {0, 3}, {-1.4, 0}], Text[lbl["t", 12], {ticks[[3]], 1}, {-1.6, -0.8}],
     Text[lbl["\[Minus]t", 12], {ticks[[3]], -1}, {-1.2, 0.8}]},
   FrameLabel -> {lbl["wavevector along \[CapitalGamma] \[Rule] K \[Rule] M \[Rule] \[CapitalGamma]"], lbl["E / t   (from the on-site energy)"]},
   PlotLabel -> lbl["Graphene bands along the high-symmetry path", 14],
   ImageSize -> 620, AspectRatio -> 0.75];

fig5 = Legended[fig5Plot, {
    Placed[LineLegend[{Directive[RGBColor[0.85, 0.35, 0.25], AbsoluteThickness[2.5]], Directive[RGBColor[0.25, 0.45, 0.85], AbsoluteThickness[2.5]],
       Directive[Dashed, Gray, AbsoluteThickness[1.2]]},
      {lbl[Row[{Subscript["E", "+"], " (upper band)"}], 13], lbl[Row[{Subscript["E", "-"], " (lower band)"}], 13], lbl["E = 0 (on-site energy)", 13]},
      LegendMarkerSize -> {28, 12}], Right]}];

showFigure[fig5, "p3_bands_path.png"];


(* ::Section:: *)
(*PART 4: Fermi surfaces for several chemical potentials (Figures 6, 7)*)


ClearAll @@ Complement[Names["Global`*"], {"exportFigures", "figDir", "baseDir", "showFigure", "muList"}];
$Assumptions = True;


(* ::Section:: *)
(*Part 4.1  Bands and first Brillouin zone (from Parts 1 and 2)*)


(* k = (x, y) in units of 2 Pi/a, so kx a = 2 Pi x and Sqrt[3] ky a/2 = Sqrt[3] Pi y.
   |f(k)| from Part 2; Max[0, ...] only guards against -1e-16 rounding under the square root. *)
absf[x_, y_] := Sqrt[Max[0, 3 + 2 Cos[2 Pi x] + 4 Cos[Pi x] Cos[Sqrt[3] Pi y]]];

(* the two bands, measured from eps in units of t *)
Eplus[x_, y_] := absf[x, y];
Eminus[x_, y_] := -absf[x, y];

(* first BZ (Part 1): |ky| <= 2 Pi/(Sqrt[3] a), |kx +- ky/Sqrt[3]| <= 4 Pi/(3 a) *)
inBZ[x_, y_] := Abs[y] <= 1/Sqrt[3] && Abs[x + y/Sqrt[3]] <= 2/3 && Abs[x - y/Sqrt[3]] <= 2/3;

hex = N[Table[2/3 {Cos[j Pi/3], Sin[j Pi/3]}, {j, 0, 6}]];        (* corners; even j: K, odd j: K' *)
Kpts = hex[[{1, 3, 5}]]; Kppts = hex[[{2, 4, 6}]];
Mpts = N[Table[1/Sqrt[3] {Cos[Pi/6 + j Pi/3], Sin[Pi/6 + j Pi/3]}, {j, 0, 5}]];  (* edge midpoints *)
uG = {0., 0.}; uK = hex[[1]]; uKp = hex[[2]]; uM = Mpts[[1]];

(* reciprocal primitive vectors in units of 2 Pi/a (Part 1) *)
ub1 = {1, -1/Sqrt[3]}; ub2 = {0, 2/Sqrt[3]};


(* ::Section:: *)
(*Part 4.2  Fermi surface: which band, which shape*)


(* occupied part of the band that crosses mu (the other band is completely full or completely empty) *)
occupiedQ[x_, y_, mu_] := If[mu > 0, absf[x, y] < mu, absf[x, y] > -mu];

(* |f| at the high-symmetry points: 3 at Gamma, 0 at K and K', 1 at M *)
Print["|f| at Gamma, K, K', M: ", Chop[N[{absf @@ uG, absf @@ uK, absf @@ uKp, absf @@ uM}]]];

(* check 1: at |mu| = t the Fermi line is the hexagon through the six M points.
   Along the straight segment between two neighbouring M points, |f|^2 stays exactly 1. *)
segM = Table[Mpts[[1]] + s (Mpts[[2]] - Mpts[[1]]), {s, 0., 1., 0.02}];
Print["max | |f|^2 - 1 | along the segment M1-M2: ", Max[Abs[(absf @@ # )^2 - 1] & /@ segM]];

(* check 2: Dirac cone. Near K, |f(K + q)| = (Sqrt[3]/2) a |q| to first order.
   In units of 2 Pi/a (q = 2 Pi d) the ratio |f| / (Sqrt[3] Pi d) must tend to 1. *)
dSmall = 10.^-4;
Print["|f(K + q)| / ((Sqrt[3]/2) a |q|) for six directions of q: ",
  Table[absf @@ (uK + dSmall {Cos[th], Sin[th]})/(Sqrt[3] Pi dSmall), {th, 0., 5 Pi/3, Pi/3}]];
(* so for small |mu| each Fermi line is a circle of radius qF = 2 |mu - eps|/(Sqrt[3] t a) around K and K' *)
qF[mu_] := Abs[mu]/(Sqrt[3] Pi);   (* in units of 2 Pi/a *)

(* shape of the Fermi surface, from the values of |f| at Gamma (3), M (1), K and K' (0) *)
shape[mu_] := Which[
   mu == 0, "Dirac points K and K'",
   Abs[mu] < 1, If[mu > 0, "electron pockets around K and K'", "hole pockets around K and K'"],
   Abs[mu] == 1, "hexagon through the M points",
   Abs[mu] < 3, If[mu > 0, "hole pocket around \[CapitalGamma]", "electron pocket around \[CapitalGamma]"],
   True, "none (band full or empty)"];


(* ::Section:: *)
(*Part 4.3  Electrons per primitive cell n(mu)*)


nGrid = 400;
gridF = Flatten[Table[absf @@ ((s ub1 + r ub2)), {s, (Range[nGrid] - 0.5)/nGrid}, {r, (Range[nGrid] - 0.5)/nGrid}]];
nElectrons[mu_] := 2 (Count[gridF, v_ /; -v < mu] + Count[gridF, v_ /; v < mu])/Length[gridF];

nTable = Table[{mu, If[mu > 0, "upper", If[mu < 0, "lower", "both touch"]], shape[mu], Round[nElectrons[mu], 0.001]}, {mu, muList}];
Print[TableForm[nTable, TableHeadings -> {None, {"(mu - eps)/t", "band crossed", "Fermi surface", "electrons per cell n"}}]];

(* checks: half filling at mu = eps (one electron per carbon atom, two atoms per cell),
   particle-hole symmetry n(mu) + n(-mu) = 4, and n = 5/2 exactly at |mu| = t (the hexagon encloses 3/4 of the BZ) *)
Print["n(0) = ", nElectrons[0], "   n(0.5) + n(-0.5) = ", nElectrons[0.5] + nElectrons[-0.5], "   n(1) = ", N[nElectrons[1]], " (exact value 5/2)"];


(* ::Section:: *)
(*Part 4.4  Figures*)


lbl[e_] := lbl[e, 13];
lbl[e_, sz_] := Style[e, sz, FontFamily -> "Times"];
fsStyle = Directive[Red, AbsoluteThickness[2.2]];
bzStyle = Directive[Darker[Orange], AbsoluteThickness[1.8]];
occStyle = Directive[Opacity[0.45], RGBColor[0.55, 0.7, 1]];
win = {{-0.78, 0.78}, {-0.66, 0.66}};

(* the high-symmetry points and their labels *)
hsPoints[sz_] := {PointSize[0.03],
   Black, Point[uG], Blue, Point[Join[Kpts, Kppts]], Darker[Green], Point[Mpts],
   Black, Text[lbl["\[CapitalGamma]", sz], uG, {1.6, 1.4}],
   Blue, Text[lbl["K", sz], uK, {-1.8, 0}], Text[lbl["K\[Prime]", sz], uKp, {-1.4, -1.2}],
   Darker[Green], Text[lbl["M", sz], uM, {-1.6, -1}]};

muText[mu_] := Row[{"\[Mu] \[Minus] \[CurlyEpsilon] = ", If[mu == 0, "0", Row[{mu, " t"}]]}];

fermiPanel[mu_] := Show[
   Graphics[{}],
   If[mu != 0,
    RegionPlot[inBZ[x, y] && occupiedQ[x, y, mu], {x, -0.7, 0.7}, {y, -0.6, 0.6},
     PlotPoints -> 70, MaxRecursion -> 3, BoundaryStyle -> None, PlotStyle -> occStyle], Graphics[{}]],
   If[mu != 0 && Abs[mu] < 3,
    ContourPlot[absf[x, y] == Abs[mu], {x, -0.7, 0.7}, {y, -0.6, 0.6},
     RegionFunction -> Function[{x, y}, inBZ[x, y]], ContourStyle -> fsStyle, PlotPoints -> 70, MaxRecursion -> 3],
    Graphics[{}]],
   Graphics[{bzStyle, Line[hex], If[mu == 0, {Red, PointSize[0.045], Point[Join[Kpts, Kppts]]}, {}], hsPoints[12]}],
   PlotRange -> win, AspectRatio -> Automatic, Frame -> True, ImageSize -> 300,
   FrameTicks -> {{{-0.5, 0, 0.5}, None}, {{-0.5, 0, 0.5}, None}},
   FrameLabel -> {lbl[Row[{Subscript["k", "x"], " (2\[Pi]/a)"}], 11], lbl[Row[{Subscript["k", "y"], " (2\[Pi]/a)"}], 11]},
   PlotLabel -> Column[{lbl[muText[mu], 14], lbl[Style[shape[mu], Italic], 11]}, Alignment -> Center]];

(* Figure 6: one panel per chemical potential *)
fig6 = Legended[
   GraphicsGrid[Partition[fermiPanel /@ muList, 3], Spacings -> {10, 10}, ImageSize -> 950],
   {Placed[SwatchLegend[{occStyle}, {lbl["occupied states of the band that crosses \[Mu]"]}, LegendMarkerSize -> 16], Below],
    Placed[LineLegend[{fsStyle, bzStyle}, {lbl[Row[{"Fermi surface E(", Style["k", Bold], ") = \[Mu]"}]], lbl["first Brillouin zone edge"]},
      LegendMarkerSize -> {28, 12}], Below],
    Placed[PointLegend[{Black, Blue, Darker[Green], Red},
      {lbl["\[CapitalGamma]"], lbl["K, K\[Prime]"], lbl["M"], lbl["Fermi surface at \[Mu] = \[CurlyEpsilon] (Dirac points)"]},
      LegendMarkers -> Graphics[Disk[]], LegendMarkerSize -> 10], Below]}];
showFigure[fig6, "p4_fermi_surfaces.png"];

(* Figure 7: all Fermi lines in one zone. +mu and -mu give the same line, so each line is labelled by |mu - eps| *)
absMuList = {0.25, 0.5, 1, 1.5, 2, 2.5, 2.9};
lineCols = Table[ColorData["Rainbow"][(j - 1)/(Length[absMuList] - 1)], {j, Length[absMuList]}];
fig7 = Legended[
   Show[
    ContourPlot[absf[x, y], {x, -0.7, 0.7}, {y, -0.6, 0.6}, Contours -> absMuList, ContourShading -> None,
     ContourStyle -> (Directive[#, AbsoluteThickness[2]] & /@ lineCols),
     RegionFunction -> Function[{x, y}, inBZ[x, y]], PlotPoints -> 80, MaxRecursion -> 3],
    Graphics[{bzStyle, Line[hex], hsPoints[16]}],
    PlotRange -> win, AspectRatio -> Automatic, Frame -> True, ImageSize -> 560,
    FrameLabel -> {lbl[Row[{Subscript["k", "x"], "  (units of 2\[Pi]/a)"}]], lbl[Row[{Subscript["k", "y"], "  (units of 2\[Pi]/a)"}]]},
    PlotLabel -> lbl["Fermi surfaces of graphene for several chemical potentials", 15]],
   {Placed[LineLegend[Append[Directive[#, AbsoluteThickness[2]] & /@ lineCols, bzStyle],
      Append[lbl[Row[{"|\[Mu] \[Minus] \[CurlyEpsilon]| = ", #, " t"}]] & /@ absMuList, lbl["first Brillouin zone edge"]],
      LegendMarkerSize -> {28, 12}], Right],
    Placed[PointLegend[{Black, Blue, Darker[Green]},
      {lbl["\[CapitalGamma]"], lbl["K, K\[Prime] (Fermi surface at \[Mu] = \[CurlyEpsilon])"], lbl["M"]},
      LegendMarkers -> Graphics[Disk[]], LegendMarkerSize -> 10], Right]}];
showFigure[fig7, "p4_fermi_lines_all.png"];

Print["Done: all seven figures drawn."];
