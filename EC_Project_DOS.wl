(* ::Package:: *)

(* ::Title:: *)
(*PHYS 459 Project: Density of States (DOS) calculator*)
(*Numerical DOS for any spectrum, tested on free electrons and applied to the 1D chain, the 2D square lattice and 1D phonons*)


(* ::Text:: *)
(*Set exportFigures = True (SETTINGS, below) to also save them as PNG files in figDir.*)
(*The calculator needs only a list of energies (the spectrum). It returns g(E) by two methods from the lectures: counting states per energy bin (histogram) and summing Lorentzian-broadened delta functions.*)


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

(* Free electrons (units: hbar^2/(2m) = 1, so E = k^2; lengths in units of l, energies in units of hbar^2/(2 m l^2)) *)
kmax = 2.;                         (* k-points kept: |k_i| <= kmax, so every state with E <= kmax^2 = 4 is included *)
Emax = 3.6;                        (* plot range 0 <= E <= Emax, safely below kmax^2 *)
boxL  = <|1 -> 5000, 2 -> 400, 3 -> 120|>;     (* box length L (BvK) in each dimension d *)
binFE = <|1 -> 0.05, 2 -> 0.1, 3 -> 0.1|>;     (* histogram bin width dE *)
etaFE = 0.05;                                 (* Lorentzian width eta *)

(* Lattices (energies in units of t for electrons, hbar Sqrt[kappa/m] for phonons) *)
nChain  = 2000;     (* number of sites of the 1D chain (and of the phonon chain) *)
nSquare = 400;      (* the square lattice has nSquare x nSquare sites *)
binLat  = 0.05;     (* histogram bin width *)
etaLat  = 0.05;     (* Lorentzian width *)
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

(* colours used in every figure *)
cHist = RGBColor[0.12, 0.47, 0.71];   (* histogram: blue *)
cLor  = RGBColor[0.89, 0.10, 0.11];   (* Lorentzian: red *)
cAna  = Black;                        (* analytical result: black dashed *)
cBand = RGBColor[0.17, 0.63, 0.17];   (* free-electron band-edge approximation: green dotted *)


(* ::Section:: *)
(*1. The DOS calculator*)


(* ::Text:: *)
(*Method 1, histogram (Lecture 16, "literal definition"): g(E) ~ (number of states with energy in [E, E + dE]) / dE.*)
(*Method 2, Lorentzian (Lecture 16): replace each delta function by eta / (Pi ((E - E_a)^2 + eta^2)) and add them up.*)


(* histogram: returns {{E_center, g}, ...} on bins of width dE between emin and emax *)
dosHistogram[energies_List, {emin_, emax_, dE_}, norm_] := Module[{edges, counts},
   edges = Range[emin, emax, dE];
   counts = BinCounts[energies, {edges}];
   Transpose[{Most[edges] + dE/2, N[counts/(dE norm)]}]];

(* Lorentzian: returns {{E, g}, ...} on the energy grid egrid *)
dosLorentzian[energies_List, egrid_List, eta_, norm_] := Module[{en = N[energies]},
   Transpose[{egrid, Table[Total[eta/((e - en)^2 + eta^2)]/(Pi norm), {e, egrid}]}]];

(* number of states = integral of g dE (sum rule check) *)
dosArea[data_, dE_] := Total[data[[All, 2]]] dE;

(* histogram drawn as a staircase: each bin is a flat segment from E - dE/2 to E + dE/2 *)
stepPath[hist_, dE_] := Flatten[{{#[[1]] - dE/2, #[[2]]}, {#[[1]] + dE/2, #[[2]]}} & /@ hist, 1];


(* ::Text:: *)
(*Spectra. Born-von Karman boundary conditions give k = 2 Pi n / L (free electrons in a box of length L) or k a = 2 Pi n / N (a ring of N sites) (Lectures 4 and 8).*)


(* free electrons in d dimensions: E = kx^2 + ... (hbar^2/2m = 1), all k-points with |k_i| <= kmax *)
freeElectronEnergies[d_Integer, L_, kmax_] := Module[{n, k2, en},
   n = Floor[kmax L/(2 Pi)];
   k2 = N[(2 Pi Range[-n, n]/L)^2];
   en = k2;
   Do[en = Flatten[Outer[Plus, en, k2]], {d - 1}];
   en];

(* allowed k a in the first Brillouin zone [-Pi, Pi) for a ring of n sites *)
kaGrid[n_Integer] := N[2 Pi Range[0, n - 1]/n - Pi];

chainEnergies[n_] := -2 Cos[kaGrid[n]];                              (* 1D chain, E/t = -2 cos ka (Lecture 8) *)
squareEnergies[n_] := Module[{e1 = -2 Cos[kaGrid[n]]}, Flatten[Outer[Plus, e1, e1]]];  (* E/t = -2(cos kx a + cos ky a) (Lecture 16) *)
phononEnergies[n_] := 2 Abs[Sin[kaGrid[n]/2]];                       (* hbar omega / (hbar Sqrt[kappa/m]) = 2|sin(ka/2)| (Lectures 19, 20) *)


(* ::Section:: *)
(*2. Analytical results from the notes*)


(* free electrons, one spin, per unit length/area/volume, hbar^2/2m = 1 (Lecture 4) *)
gFree[1][e_] := 1/(2 Pi Sqrt[e]);
gFree[2][e_] := 1/(4 Pi);
gFree[3][e_] := Sqrt[e]/(4 Pi^2);

(* 1D chain, per site, units 1/t (Lecture 9) *)
gChain[e_] := If[Abs[e] < 2, 1/(Pi Sqrt[4 - e^2]), 0];

(* 1D phonons, per mode, units 1/(hbar Sqrt[kappa/m]) (Assignment 7, Q2) *)
gPhonon[e_] := If[0 <= e < 2, 2/(Pi Sqrt[4 - e^2]), 0];

(* 2D square lattice, per site, units 1/t: one integral left after the delta function removes ky (derivation in the report appendix) *)
gSquareIntegral[e_?NumericQ] := If[Abs[e] >= 4, 0,
   (1/Pi^2) NIntegrate[If[Abs[e + 2 Cos[x]] < 2, 1/Sqrt[4 - (e + 2 Cos[x])^2], 0],
     {x, 0, Pi}, Method -> "GlobalAdaptive", MaxRecursion -> 20, PrecisionGoal -> 6]];
(* the same integral in closed form (complete elliptic integral of the first kind, parameter m = k^2) *)
gSquare[e_] := If[Abs[e] < 4, EllipticK[1 - e^2/16]/(2 Pi^2), 0];

(* band-edge (effective-mass) approximations, drawn only near the band bottom: free electrons with hbar^2/(2 meff) = t a^2, energy measured from the band bottom *)
gChainEdge[e_] := If[e > -2, 1/(2 Pi Sqrt[e + 2]), 0];    (* per site: gFree[1] with L -> a, E -> E + 2t *)
gSquareEdge[e_] := If[e > -4, 1/(4 Pi), 0];               (* per site: gFree[2] with A -> a^2 *)


(* ::Section:: *)
(*3. Test: free electrons in 1D, 2D and 3D*)


freeResults = Table[
   Module[{L = boxL[d], dE = binFE[d], en, hist, lor, egrid},
    en = freeElectronEnergies[d, L, kmax];
    egrid = Range[etaFE/2, Emax, etaFE/2];
    hist = dosHistogram[en, {0, Emax, dE}, L^d];
    lor = dosLorentzian[Select[en, # <= kmax^2 + 10 etaFE &], egrid, etaFE, L^d];
    Print["d = ", d, ": L = ", L, ", states with E <= ", kmax^2, ": ", Count[en, x_ /; x <= kmax^2],
     ";  states counted in [0, Emax] = ", dosArea[hist, dE] L^d,
     ";  analytical = ", NIntegrate[gFree[d][x], {x, 0, Emax}] L^d];
    d -> <|"hist" -> hist, "lor" -> lor, "states" -> Length[en]|>],
   {d, 1, 3}] // Association;


freePanel[d_] := Module[{res = freeResults[d], ymax},
   ymax = {0.5, 0.15, 0.08}[[d]];
   Show[
    Graphics[{cHist, Thickness[0.004], Line[stepPath[res["hist"], binFE[d]]]}],
    Graphics[{cLor, Thickness[0.004], Line[res["lor"]]}],
    Plot[gFree[d][e], {e, 0.001, Emax}, PlotStyle -> {cAna, Dashed, Thickness[0.004]}],
    PlotRange -> {{0, Emax}, {0, ymax}}, PlotRangeClipping -> True, Frame -> True, Axes -> False, AspectRatio -> 1/GoldenRatio,
    FrameLabel -> {"E  (units of \!\(\*SuperscriptBox[\(\[HBar]\), \(2\)]\)/(2m\!\(\*SuperscriptBox[\(\[ScriptL]\), \(2\)]\)))",
      {"\!\(\*SubscriptBox[\(g\), \(1D\)]\)/L", "\!\(\*SubscriptBox[\(g\), \(2D\)]\)/A", "\!\(\*SubscriptBox[\(g\), \(3D\)]\)/V"}[[d]] <>
       "  (units of " <> {"1/(\[ScriptL]\[CenterDot]E)", "1/(\!\(\*SuperscriptBox[\(\[ScriptL]\), \(2\)]\)\[CenterDot]E)", "1/(\!\(\*SuperscriptBox[\(\[ScriptL]\), \(3\)]\)\[CenterDot]E)"}[[d]] <> ")"},
    PlotLabel -> Style[{"(a) 1D", "(b) 2D", "(c) 3D"}[[d]] <> " free electrons", 13],
    ImageSize -> 360, BaseStyle -> {FontFamily -> "Arial", 11}]];

figFree = Legended[GraphicsRow[Table[freePanel[d], {d, 1, 3}], Spacings -> 15, ImageSize -> 1150],
   Placed[LineLegend[{Directive[cHist, Thickness[0.004]], Directive[cLor, Thickness[0.004]], Directive[cAna, Dashed, Thickness[0.004]]},
     {"numerical, histogram (bin dE)", "numerical, Lorentzian (width \[Eta] = " <> ToString[etaFE] <> ")", "analytical (Lecture 4)"},
     LegendLayout -> "Row"], Below]];
showFigure[figFree, "f1_free_electrons.png"];


(* ::Section:: *)
(*4. The 1D chain, the 2D square lattice and 1D phonons*)


lattice[name_, en_, norm_, {emin_, emax_}] := <|
   "hist" -> dosHistogram[en, {emin, emax, binLat}, norm],
   "lor" -> dosLorentzian[en, Range[emin, emax, binLat/2], etaLat, norm]|>;

chain = lattice["chain", chainEnergies[nChain], nChain, {-3, 3}];
square = lattice["square", squareEnergies[nSquare], nSquare^2, {-5, 5}];
phonon = lattice["phonon", phononEnergies[nChain], nChain, {-0.5, 2.5}];

Print["sum rules (states per site, should be 1): chain ", dosArea[chain["hist"], binLat],
  ", square ", dosArea[square["hist"], binLat], ", phonons ", dosArea[phonon["hist"], binLat]];
Print["square lattice: closed form vs integral at E = -2t: ", gSquare[-2.], " vs ", gSquareIntegral[-2.],
  "; area of closed form = ", NIntegrate[gSquare[e], {e, -4, 0, 4}]];
Print["square lattice band edge: g(-4t) = ", gSquare[-4.], " = 1/(4 Pi t) = ", N[1/(4 Pi)]];
Print["phonons: g(0) = ", gPhonon[0], " = 1/Pi = ", N[1/Pi]];


(* dispersion panel (left, made by the caller) and DOS panel (right) for one lattice spectrum.
   The DOS is drawn sideways (E on the vertical axis) so that each feature of g(E) sits next to the part of the band that causes it. *)
latticeFigure[res_, dispPlot_, ana_, edge_, {emin_, emax_}, gmax_, labels_] := Module[{dosPlot, items, names},
   dosPlot = Show[
     Graphics[{cHist, Thickness[0.004], Line[Reverse /@ stepPath[res["hist"], binLat]]}],
     Graphics[{cLor, Thickness[0.004], Line[Reverse /@ res["lor"]]}],
     ParametricPlot[{ana[e], e}, {e, emin, emax}, PlotStyle -> {cAna, Dashed, Thickness[0.004]}, PlotPoints -> 400],
     If[edge === None, Graphics[{}], ParametricPlot[{edge[[1]][e], e}, {e, edge[[2, 1]], edge[[2, 2]]}, PlotStyle -> {cBand, Dotted, Thickness[0.005]}, PlotPoints -> 400]],
     PlotRange -> {{0, gmax}, {emin, emax}}, PlotRangeClipping -> True, Frame -> True, Axes -> False, AspectRatio -> 1/GoldenRatio,
     FrameLabel -> {labels[[2]], labels[[1]]}, PlotLabel -> Style["(b) density of states", 13],
     ImageSize -> 300, BaseStyle -> {FontFamily -> "Arial", 11}];
   items = {Directive[Black, Thickness[0.005]], Directive[cHist, Thickness[0.004]], Directive[cLor, Thickness[0.004]], Directive[cAna, Dashed, Thickness[0.004]]};
   names = {"dispersion", "numerical DOS, histogram (bin " <> ToString[binLat] <> ")",
     "numerical DOS, Lorentzian (\[Eta] = " <> ToString[etaLat] <> ")", labels[[3]]};
   If[edge =!= None, AppendTo[items, Directive[cBand, Dotted, Thickness[0.005]]]; AppendTo[names, labels[[4]]]];
   Legended[GraphicsRow[{dispPlot, dosPlot}, Spacings -> 15, ImageSize -> 760], Placed[LineLegend[items, names, LegendLayout -> {"Row", 3}], Below]]];

piTicks = {{-Pi, "-\[Pi]"}, {-Pi/2, "-\[Pi]/2"}, {0, "0"}, {Pi/2, "\[Pi]/2"}, {Pi, "\[Pi]"}};
dispOpts = {Frame -> True, Axes -> False, PlotLabel -> Style["(a) dispersion", 13], ImageSize -> 300, BaseStyle -> {FontFamily -> "Arial", 11}};

(* 1D chain *)
dispChain = Plot[-2 Cos[ka], {ka, -Pi, Pi}, PlotStyle -> {Black, Thickness[0.005]}, PlotRange -> {{-Pi, Pi}, {-3, 3}},
   FrameTicks -> {{Automatic, None}, {piTicks, None}}, FrameLabel -> {"k a", "E  (units of t)"}, Evaluate[Sequence @@ dispOpts]];
figChain = latticeFigure[chain, dispChain, gChain, {gChainEdge, {-2 + 10^-4, -1}}, {-3, 3}, 0.6,
   {"E  (units of t)", "g(E)/N  (states per site per t)", "analytical, Lecture 9",
    "1D free electrons, \!\(\*SuperscriptBox[\(\[HBar]\), \(2\)]\)/2m* = t\!\(\*SuperscriptBox[\(a\), \(2\)]\)"}];
showFigure[figChain, "f2_chain.png"];

(* 2D square lattice: dispersion along Gamma -> X -> M -> Gamma, s = path length in units of 1/a *)
sqPathK[s_?NumericQ] := Piecewise[{{{s, 0}, s <= Pi}, {{Pi, s - Pi}, s <= 2 Pi}}, {Pi, Pi} (1 - (s - 2 Pi)/(Sqrt[2] Pi))];
sqPathE[s_?NumericQ] := With[{k = sqPathK[s]}, -2 (Cos[k[[1]]] + Cos[k[[2]]])];
dispSquare = Plot[sqPathE[s], {s, 0, (2 + Sqrt[2]) Pi}, PlotStyle -> {Black, Thickness[0.005]}, PlotRange -> {{0, (2 + Sqrt[2]) Pi}, {-5, 5}},
   GridLines -> {{Pi, 2 Pi}, None}, GridLinesStyle -> Directive[Gray, Dashed],
   FrameTicks -> {{Automatic, None}, {{{0, "\[CapitalGamma]"}, {Pi, "X"}, {2 Pi, "M"}, {(2 + Sqrt[2]) Pi, "\[CapitalGamma]"}}, None}},
   FrameLabel -> {"k along \[CapitalGamma](0,0) \[Rule] X(\[Pi]/a,0) \[Rule] M(\[Pi]/a,\[Pi]/a) \[Rule] \[CapitalGamma]", "E  (units of t)"}, Evaluate[Sequence @@ dispOpts]];
figSquare = latticeFigure[square, dispSquare, gSquare, {gSquareEdge, {-4, -3}}, {-5, 5}, 0.4,
   {"E  (units of t)", "g(E)/N  (states per site per t)", "semi-analytical (Appendix)",
    "2D free electrons, \!\(\*SuperscriptBox[\(\[HBar]\), \(2\)]\)/2m* = t\!\(\*SuperscriptBox[\(a\), \(2\)]\)"}];
showFigure[figSquare, "f3_square.png"];

(* 1D phonons *)
dispPhonon = Plot[2 Abs[Sin[ka/2]], {ka, -Pi, Pi}, PlotStyle -> {Black, Thickness[0.005]}, PlotRange -> {{-Pi, Pi}, {-0.5, 2.5}},
   FrameTicks -> {{Automatic, None}, {piTicks, None}}, FrameLabel -> {"k a", "\[HBar]\[Omega]  (units of \[HBar]\!\(\*SqrtBox[\(\[Kappa]/m\)]\))"}, Evaluate[Sequence @@ dispOpts]];
figPhonon = latticeFigure[phonon, dispPhonon, gPhonon, None, {-0.5, 2.5}, 1.2,
   {"\[HBar]\[Omega]  (units of \[HBar]\!\(\*SqrtBox[\(\[Kappa]/m\)]\))", "g/N  (modes per atom per \[HBar]\!\(\*SqrtBox[\(\[Kappa]/m\)]\))", "analytical, Assignment 7 Q2"}];
showFigure[figPhonon, "f4_phonons.png"];


(* ::Section:: *)
(*5. Extra: how the numerical DOS converges*)


(* ::Text:: *)
(*The square-lattice peak at E = 0 is a logarithmic van Hove singularity. A finite lattice and a finite eta cut it off. Here the peak height is computed for several lattice sizes and widths.*)


convTable = Table[{n, eta, dosLorentzian[squareEnergies[n], {0.}, eta, n^2][[1, 2]]}, {n, {50, 100, 200, 400}}, {eta, {0.2, 0.1, 0.05, 0.02}}];
Print[TableForm[Map[NumberForm[#[[3]], 3] &, convTable, {2}],
   TableHeadings -> {Map["N = " <> ToString[#] <> "\[Times]" <> ToString[#] &, {50, 100, 200, 400}], Map["\[Eta] = " <> ToString[#] &, {0.2, 0.1, 0.05, 0.02}]}]];

(* expected peak height for a Lorentzian of width eta on top of g ~ (1/(2 Pi^2)) Log[16/|E|] : about (1/(2 Pi^2)) Log[16/eta] *)
figConv = Legended[Show[
    ListLogLinearPlot[Table[{#[[2]], #[[3]]} & /@ convTable[[i]], {i, 1, 4}], Joined -> True, PlotMarkers -> Automatic,
     PlotStyle -> Table[ColorData[97][i], {i, 4}]],
    LogLinearPlot[Log[16/eta]/(2 Pi^2), {eta, 0.015, 0.25}, PlotStyle -> {cAna, Dashed}],
    Frame -> True, FrameLabel -> {"Lorentzian width \[Eta]  (units of t)", "g(E = 0)/N  (states per site per t)"},
    ImageSize -> 380, BaseStyle -> {FontFamily -> "Arial", 11}],
   Placed[LineLegend[Append[Table[ColorData[97][i], {i, 4}], Directive[cAna, Dashed]],
     Append[Map["numerical, " <> ToString[#] <> "\[Times]" <> ToString[#] <> " sites" &, {50, 100, 200, 400}], "ln(16t/\[Eta])/(2\!\(\*SuperscriptBox[\(\[Pi]\), \(2\)]\)t)"]], Right]];
showFigure[figConv, "f5_vanhove_convergence.png"];
