(* ::Package:: *)

BeginPackage["Metal`"];


PassOptions::usage = "\
PassOptions[from,to,opts] Pass `opts` from `from` to `to`.";

NumericRootApproximant::usage = "\
NumericRootApproximant[num] Apply root approximation to `num`.";

ExpressionMainVariable::usage = "\
ExpressionMainVariable[expr] Return the main variable of `expr`.";

CoefficientSeparation::usage = "\
CoefficientSeparation[expr,x] Separate the coefficient and remaining terms from `expr(x)`.
CoefficientSeparation[expr] Separate the coefficient and remaining terms from `expr`.";

LeadingCoefficient::usage = "\
LeadingCoefficient[poly,x] Return the leading coefficient of `poly(x)`.
LeadingCoefficient[poly] Return the leading coefficient of `poly`.";

PolynomialReverse::usage = "\
PolynomialReverse[poly,x] Reverse `poly(x)`.
PolynomialReverse[poly,x,n] Reverse `poly(x)` as a degree `n` polynomial.
PolynomialReverse[poly] Reverse `poly`.
PolynomialReverse[poly,n] Reverse `poly` as a degree `n` polynomial.";

PolynomialRoots::usage = "\
PolynomialRoots[poly,x] Return roots of `poly(x)`.
PolynomialRoots[poly] Return roots of `poly`.";

PolynomialRootApproximant::usage = "\
PolynomialRootApproximant[poly,x] Apply root approximation to `poly(x)`.
PolynomialRootApproximant[poly] Apply root approximation to `poly`.";

PolynomialFit::usage = "\
PolynomialFit[expr,x,n] Fit `expr(x)` to a degree `n` polynomial.
PolynomialFit[expr,n] Fit `expr` to a degree `n` polynomial.";

ComplexFactor::usage = "\
ComplexFactor[poly,x] Factorize `poly(x)` over C.
ComplexFactor[poly] Factorize `poly` over C.";

RealFactor::usage = "\
RealFactor[poly,x] Factorize `poly(x)` over R.
RealFactor[poly] Factorize `poly` over R.";

ApartArcTan::usage = "\
ApartArcTan[expr] \:7ed9\:51fa arctan(expr) \:7684\:88c2\:9879.
ApartArcTan[expr,x] \:7ed9\:51fa arctan(expr) \:5173\:4e8e x \:7684\:88c2\:9879.";

ComplexApart::usage = "\
ComplexApart[rat,x] Return the partial fraction decomposition of `rat(x)` over C.
ComplexApart[rat] Return the partial fraction decomposition of `rat` over C.";

RealApart::usage = "\
RealApart[rat,x] Return the partial fraction decomposition of `rat(x)` over R.
RealApart[rat] Return the partial fraction decomposition of `rat` over R.";

ContinuedFractionExpand::usage = "\
ContinuedFractionExpand[f,{x,n}] \:7ed9\:51fa\:51fd\:6570 f \:7684\:524d n \:9879\:8fde\:5206\:6570\:5c55\:5f00.";

ContinuedFractionExpandPeriod::usage = "\
ContinuedFractionExpandPeriod[sqrt(r),x] \:7ed9\:51fa\:51fd\:6570 sqrt(r) \:7684\:8fde\:5206\:6570\:5c55\:5f00\:6700\:5c0f\:5468\:671f.";

FromContinuedFractionExpand::usage = "\
FromContinuedFractionExpand[list] \:6839\:636e list \:6784\:9020\:8fde\:5206\:6570.";

IBP::usage = "\
IBP[u,x] \:7ed9\:51fa \[Integral]u \[DifferentialD]v \:7684\:5206\:90e8\:79ef\:5206.
IBP[u,v,x] \:7ed9\:51fa \[Integral]u \[DifferentialD]x \:7684\:5206\:90e8\:79ef\:5206.
IBP[u,{x,a,b}] \:7ed9\:51fa \[Integral]_a^b u \[DifferentialD]x \:7684\:5206\:90e8\:79ef\:5206.
IBP[u,v,{x,a,b}] \:7ed9\:51fa \[Integral]_a^b u \[DifferentialD]v \:7684\:5206\:90e8\:79ef\:5206.";

IBS::usage = "\
IBS[f,ex==et] \:7ed9\:51fa \[Integral]f \[DifferentialD]x \:6362\:5143 ex==et \:540e\:7684\:7ed3\:679c.
IBS[f,x==et,t] \:7ed9\:51fa \[Integral]f \[DifferentialD]x \:6362\:5143 x==et \:540e\:7684\:7ed3\:679c.
IBS[f,ex==t,x] \:7ed9\:51fa \[Integral]f \[DifferentialD]x \:6362\:5143 ex==t \:540e\:7684\:7ed3\:679c.
IBS[f,ex==et,x,t] \:7ed9\:51fa \[Integral]f \[DifferentialD]x \:6362\:5143 ex==et \:540e\:7684\:7ed3\:679c.
IBS[f,{a,b},ex==et] \:7ed9\:51fa \[Integral]_a^b f \[DifferentialD]x \:6362\:5143 ex==et \:540e\:7684\:7ed3\:679c.
IBS[f,{a,b},x==et,t] \:7ed9\:51fa \[Integral]_a^b f \[DifferentialD]x \:6362\:5143 x==et \:540e\:7684\:7ed3\:679c.
IBS[f,{a,b},ex==t,x] \:7ed9\:51fa \[Integral]_a^b f \[DifferentialD]x \:6362\:5143 ex==t \:540e\:7684\:7ed3\:679c.
IBS[f,{a,b},ex==et,x,t] \:7ed9\:51fa \[Integral]_a^b f \[DifferentialD]x \:6362\:5143 ex==et \:540e\:7684\:7ed3\:679c.";

IntegrateCF::usage = "\
IntegrateCF[expr,x] \:4f7f\:7528\:8fde\:5206\:6570\:5c55\:5f00\:6cd5\:6c42 expr \:5173\:4e8e x \:7684\:4e0d\:5b9a\:79ef\:5206.";

IgusaClebschI2::usage = "\
IgusaClebschI2[poly,x] \:8fd4\:56de\:4e8f\:683c 2 \:66f2\:7ebf y^2 = p(x) \:7684 Igusa-Clebsch \:4e0d\:53d8\:91cf I_2.";

IgusaClebschI4::usage = "\
IgusaClebschI4[poly,x] \:8fd4\:56de\:4e8f\:683c 2 \:66f2\:7ebf y^2 = p(x) \:7684 Igusa-Clebsch \:4e0d\:53d8\:91cf I_4.";

IgusaClebschI6::usage = "\
IgusaClebschI6[poly,x] \:8fd4\:56de\:4e8f\:683c 2 \:66f2\:7ebf y^2 = p(x) \:7684 Igusa-Clebsch \:4e0d\:53d8\:91cf I_6.";

IgusaClebschI10::usage = "\
IgusaClebschI10[poly,x] \:8fd4\:56de\:4e8f\:683c 2 \:66f2\:7ebf y^2 = p(x) \:7684 Igusa-Clebsch \:4e0d\:53d8\:91cf I_10.";

IgusaClebschInvariants::usage = "\
IgusaClebschInvariants[poly,x] \:8fd4\:56de\:4e8f\:683c 2 \:66f2\:7ebf y^2 = p(x) \:7684 Igusa-Clebsch \:4e0d\:53d8\:91cf.";
(* \:51fa\:4e8e\:6027\:80fd\:8003\:8651\:524d\:56db\:4e2a\:51fd\:6570\:672a\:7ea6\:675f\:53c2\:6570 *)

EllipticIntegralTransformOrder::usage = "\
EllipticIntegralTransformOrder[poly,x] \:8fd4\:56de\:5c06\:4e8f\:683c 2 \:66f2\:7ebf y^2 = p(x) \:76f8\:5173\:8d85\:692d\:5706\:79ef\:5206\:53d8\:6362\:4e3a\:692d\:5706\:79ef\:5206\:9700\:8981\:7684\:9636\:6570";

FastComplexPlot3D::usage = "\
FastComplexPlot3D[f,{x,xmin,xmax},n] \:751f\:6210\:51fd\:6570 f \:5173\:4e8e x \:7684\:4e09\:7ef4\:590d\:5e73\:9762\:7ed8\:56fe.";

SamplingFunction;
GenerateConstant;
SimplifyFunction;


Begin["`Private`"];


(* ::Section:: *)
(*Utility*)


(* ::Subsection:: *)
(*PassOptions*)


PassOptions[from_, to_, opts: OptionsPattern[]] := Sequence @@ FilterRules[{opts, Sequence @@ Options@from}, Options@to];


(* ::Input:: *)
(*{AspectRatio,Missing}/.{PassOptions[Plot, Plot3D, AspectRatio -> 1,Missing->Indeterminate]}// RepeatedTiming*)


(* ::Section:: *)
(*Numeric*)


Options[NumericRootApproximant] = {Root -> True, WorkingPrecision -> MachinePrecision};

NumericRootApproximant[num_, OptionsPattern[]] := With[
    {
        convertRoot = If[OptionValue@Root, Identity, ToRadicals],
        precision   = OptionValue@WorkingPrecision
    },
    convertRoot@RootApproximant@If[NumericQ@num, num, N[num, precision]]
];


(* ::Input:: *)
(*test=q^(1/5) QPochhammer[q,q^5] QPochhammer[q^4,q^5]/(QPochhammer[q^2,q^5] QPochhammer[q^3,q^5])/.q->E^(-2 Pi);*)
(*FullSimplify@test//RepeatedTiming*)
(*NumericRootApproximant@test//RepeatedTiming*)
(*NumericRootApproximant[12.483941188055107971999046060215,Root->False]//RepeatedTiming*)
(**)


(* ::Section:: *)
(*Expression*)


(* ::Subsection:: *)
(*ExpressionMainVariable*)


emvSymbols := Symbol /@ Characters @ "xyztuvw";


ExpressionMainVariable[expr_] := SelectFirst[emvSymbols, !FreeQ[expr, #] &, FirstCase[expr, _Symbol? (Not @* NumericQ), Symbol, {-1}]];


(* ::Input:: *)
(*ExpressionMainVariable/@{1,a,x,a/(a+x),E^x,Sin[\[Theta]]}//RepeatedTiming*)


(* ::Subsection:: *)
(*CoefficientSeparation*)


CoefficientSeparation[expr_, x_Symbol] := If[FreeQ[expr, x], {expr, 1}, Replace[expr, Longest@c_. r_ /; FreeQ[c, x] :> {c, r}]];
CoefficientSeparation[expr_] := CoefficientSeparation[expr, ExpressionMainVariable@expr];


(* ::Input:: *)
(*CoefficientSeparation[#,x]&/@{0,(a+b)/2,2/(a+b),(a+b)/(2x),x,-x}//RepeatedTiming*)
(*CoefficientSeparation[#,x]&/@{2a Sin[x]+4a x,2a Sin[x]+4a x//Simplify}*)


(* ::Section:: *)
(*Polynomial*)


(* ::Subsection:: *)
(*LeadingCoefficient*)


LeadingCoefficient[poly_, x_Symbol] := Coefficient[poly, x, Exponent[poly, x]];
LeadingCoefficient[poly_] := LeadingCoefficient[poly, ExpressionMainVariable@poly];


(* ::Input:: *)
(*LeadingCoefficient[#,x]&/@{1,3x^3-x^2+1,-1/4 x^2+1}//RepeatedTiming*)


(* ::Subsection:: *)
(*PolynomialReverse*)


PolynomialReverse[poly_, x_Symbol] := FromDigits[CoefficientList[poly, x], x];
PolynomialReverse[poly_, x_Symbol, n_Integer] := FromDigits[CoefficientList[poly, {x}, {n + 1}], x];

PolynomialReverse[poly_] := PolynomialReverse[poly, ExpressionMainVariable@poly];
PolynomialReverse[poly_, n_Integer] := PolynomialReverse[poly, ExpressionMainVariable@poly, n];


(* ::Input:: *)
(*PolynomialReverse[a x^4+b x^3+c x^2+d x+e,x]//RepeatedTiming*)
(*PolynomialReverse[x+1,x,2]//RepeatedTiming*)


(* ::Subsection:: *)
(*PolynomialRoots*)


Options[PolynomialRoots] = {Root -> True};

PolynomialRoots[poly_, x_Symbol, OptionsPattern[]] := With[{showRoot = OptionValue@Root},
    Values@Join@ToRules@Roots[poly == 0, x, Cubics -> !showRoot, Quartics -> !showRoot]
];
PolynomialRoots[poly_, opts: OptionsPattern[]] := PolynomialRoots[poly, ExpressionMainVariable@poly, opts];


(* ::Input:: *)
(*tests={1,x+2(x-1),3x^2-4,x^3-x+1,2x^4-x+1};*)
(*SolveValues[#==0,x,Cubics->False,Quartics->False]&/@tests//Column//RepeatedTiming*)
(*PolynomialRoots[#,x]&/@tests//Column//RepeatedTiming*)


(* ::Subsection:: *)
(*PolynomialRootApproximant*)


PolynomialRootApproximant[poly_, x_Symbol] := FromDigits[RootApproximant@Reverse@CoefficientList[poly, x], x];
PolynomialRootApproximant[poly_] := PolynomialRootApproximant[poly, ExpressionMainVariable@poly];


(* ::Input:: *)
(*PolynomialRootApproximant[#,x]&/@{*)
(*12.4839411880551079719990460602151902980707014541089842238980666293350073603842403768400343526743627915530741297725467,0.0004451183409375643161809992946796098532659056946184070129760214843561697710836980353795023409035727841522219923812+0.0313471893268560893839089749092074553486347633759919308901113309235823869905837499332870757330334211854150054127592x+0.3365872782516560883377401360337685754578375977007642403548030231167455184808257798028720862212793023106416430504819x^2+x^3,*)
(*0.0659483235720349337722247525188501528217737911194147688016923516305769591286599463361129043540128113481383205426679 + x - *)
(*  0.15844319526240245845293533817032889748345127401442805810150966378058671985855724019913515312683*)
(*}//RepeatedTiming*)


(* ::Subsection:: *)
(*PolynomialFit*)


Options[PolynomialFit] = {SamplingFunction -> (RandomReal[{# - 1, #}, WorkingPrecision -> 100] &)};

PolynomialFit[expr_, x_Symbol, n_Integer, OptionsPattern[]] := With[{func = OptionValue@SamplingFunction},
    InterpolatingPolynomial[Array[(x |-> {x, expr}) @* func, n + 1], x]
];
PolynomialFit[expr_, n_Integer, opts: OptionsPattern[]] := PolynomialFit[expr, ExpressionMainVariable@expr, n, opts];


(* ::Input:: *)
(*PolynomialFit[*)
(*Sqrt[*)
(*(-1.4243937934093903534275602521184661276558762949239483847068969623293897678182055765058930143822501391706888575283855 - 6.0787493630995370367389902780988235953539889166633008007447761863912557916514633380934566468811399031536693618508851 I) x^4*)
(*] + (0.1265838313471097656090092241738339559127332734980956061161124301082018973962819431060381450553047503939767784167368 - 0.1433841774990603527474956104390376637267704512903784882762956802663793694099468259038896875014593581088789647013074 I) Sqrt[*)
(*(-1.4243937934093903534275602521184661276558762949239483847068969623293897678182055765058930143822501391706888575283855 - 6.0787493630995370367389902780988235953539889166633008007447761863912557916514633380934566468811399031536693618508851 I) x^4*)
(*] /x^2 -*)
(* (0.635319477339810577282757691757459211318031903290674735776555335743084279676082916733379590933633245481251661253907 - 0.0831879008572506827482387609833103049314327147977523420245821491725562432749498730441086414617837981003804417366339 I) Sqrt[*)
(*(-1.4243937934093903534275602521184661276558762949239483847068969623293897678182055765058930143822501391706888575283855 - 6.0787493630995370367389902780988235953539889166633008007447761863912557916514633380934566468811399031536693618508851 I) x^4*)
(*]/x,*)
(*x,*)
(*2*)
(*]//RepeatedTiming*)


(* ::Subsection:: *)
(*ComplexFactor*)


Options[ComplexFactor] = {Root -> True};

ComplexFactor[poly_, x_Symbol, OptionsPattern[]] := With[{showRoot = OptionValue@Root},
    LeadingCoefficient[poly, x] Times @@ (x - PolynomialRoots[poly, x, Root -> showRoot])
];
ComplexFactor[poly_, opts: OptionsPattern[]] := ComplexFactor[poly, ExpressionMainVariable@poly, opts];


(* ::Input:: *)
(*ComplexFactor[#,x]&/@{1,2x-1,3x^2-4,x^3-x+1,2x^4-x+1}//Column//RepeatedTiming*)
(*ComplexFactor[x^3-x+1,Root->False]*)


(* ::Subsection:: *)
(*RealFactor*)


Options[RealFactor] = {Root -> True, WorkingPrecision -> 100};

RealFactor[poly_, x_Symbol, OptionsPattern[]] := With[
    {
        convertRoot = If[OptionValue@Root, Identity, ToRadicals],
        precision   = OptionValue@WorkingPrecision
    },
    LeadingCoefficient[poly, x] Product[
        convertRoot@If[RealValuedNumericQ@r, x - r, PolynomialRootApproximant[N[(x - Re@r)^2 + Im@r^2, precision], x]],
        {r, Select[PolynomialRoots[poly, x], Im@# >= 0 &]}
    ]
];
RealFactor[poly_, opts: OptionsPattern[]] := RealFactor[poly, ExpressionMainVariable@poly, opts];


(* ::Input:: *)
(*RealFactor[#,x]&/@{1,x-1,x^2+1,x^2-1,x^4-x^2+x-1,x^4+1,x^5-1}//Column//RepeatedTiming*)
(*RealFactor[x^4-x^2+x-1, Root->False]*)


(* ::Section:: *)
(*Rational Function*)


(* ::Subsection:: *)
(*ApartArcTan*)


Options[ApartArcTan] = {GenerateConstant -> True, SimplifyFunction -> (Simplify[FunctionExpand[ComplexExpand[ToRadicals[#1]]]] & )};
ApartArcTan[expr_, x_Symbol, OptionsPattern[]] := Module[{result, re, im, count = 0, poles, sample, c = {}},
    result = Sum[{re, im} = ReIm[r]; count += Sign[im]; ArcTan[OptionValue[SimplifyFunction][(x - re)/im]],
       {r, PolynomialRoots[(#1 - #2*I & ) @@ NumeratorDenominator[Together[expr]], x]}]; If[OptionValue[GenerateConstant],
      result += Block[{nd, deg, ratio}, nd = NumeratorDenominator[Together[expr]]; deg = Exponent[nd, x]; If[Subtract @@ deg < 0, 0,
            ratio = Divide @@ Coefficient[nd, x, deg]; If[Subtract @@ deg > 0, Sign[ratio]*(Pi/2), ArcTan[ratio]]]] - count*(Pi/2);
       poles = DeleteDuplicates[SolveValues[Denominator[Together[expr]] == 0, x, Reals]]; If[Length[poles] =!= 0,
        sample = (((1/2)*Table[#1[[i]] + #1[[i + 1]], {i, Length[#1] - 1}] & )[Prepend[#1, First[#1] - 1]] & )[N[poles]];
         c = Pi*Round[(1/Pi)*Table[ArcTan[expr] - result /. x -> i, {i, sample}]];
         result += Piecewise[Prepend[Table[{c[[i + 1]], poles[[i]] < x < poles[[i + 1]]}, {i, Length[poles] - 1}], {First[c], x < First[poles]}]]]; ]; result];
ApartArcTan[expr_, opts:OptionsPattern[]] := ApartArcTan[expr, ExpressionMainVariable[expr], opts];


(* ::Input:: *)
(*ApartArcTan[{1,x,1/x,2x/(1-x^2),x^2+1,(x+Sqrt[2])/(1-Sqrt[2]x),x+1/x,x^2/(x^4-1)}]//Column//RepeatedTiming*)


(* ::Subsection:: *)
(*ComplexApart*)


Options[ComplexApart] = Options@ComplexFactor;

ComplexApart[rat_, x_Symbol, opts: OptionsPattern[]] :=
    Apart[#1 / ComplexFactor[#2, x, PassOptions[ComplexFactor, ComplexApart, opts]] & @@ NumeratorDenominator@Together@rat, x];
ComplexApart[rat_, opts: OptionsPattern[]] := ComplexApart[rat, ExpressionMainVariable@rat, opts];


(* ::Input:: *)
(*tests={1,(x+2)/(2x-1),(4x^4+2x^2-x+1)/(3x^2-4),(x+1)^2/(2 (x^2+1)^2 (x-2)^2)};*)
(*PartialFractions[#,x]&/@tests//Column//RepeatedTiming*)
(*ComplexApart[#,x]&/@tests//Column//RepeatedTiming*)


(* ::Subsection:: *)
(*RealApart*)


Options[RealApart] = Options@RealFactor;

RealApart[rat_, x_Symbol, opts: OptionsPattern[]] :=
    Apart[#1 / RealFactor[#2, x, PassOptions[RealApart, RealFactor, opts]] & @@ NumeratorDenominator@Together@rat, x];
RealApart[rat_, opts: OptionsPattern[]] := RealApart[rat, ExpressionMainVariable@rat, opts];


(* ::Input:: *)
(*tests={1,1/(x^4+1),1/(x^2-5),1/(x^4+x^2-1)};*)
(*PartialFractions[#,x,Extension->Reals]&/@tests//Column//RepeatedTiming*)
(*RealApart[#,x]&/@tests//Column//RepeatedTiming*)


(* ::Section:: *)
(*Continued Fraction*)


(* ::Subsection:: *)
(*ContinuedFractionExpand*)


ContinuedFractionExpand[f_, {x_Symbol, n_Integer}] := Module[{a, b = f}, Quiet[Table[a = Normal[Series[b, {x, Infinity, 0}]]; b = FullSimplify[1/(b - a)]; a,
      {i, n}], Series::sbyc]];


(* ::Input:: *)
(*ContinuedFractionExpand[Sqrt[x^4+4x^3-6x^2+4x+1],{x,10}]//RepeatedTiming*)
(*ContinuedFractionExpand[Sqrt[x^8+2 x^7+7 x^6+6 x^5-x^4-10 x^3-6 x^2+1],{x,100}]//Short//RepeatedTiming*)


(* ::Subsection:: *)
(*ContinuedFractionExpandPeriod*)


Options[ContinuedFractionExpandPeriod] = {MaxIterations -> 100};
ContinuedFractionExpandPeriod::lim = "Iteration limit of `1` exceeded.";
ContinuedFractionExpandPeriod[Sqrt[rad_], x_Symbol, OptionsPattern[]] /; PolynomialQ[rad, x] && SquareFreeQ[rad, x] :=
   Module[{lim = OptionValue[MaxIterations], r, n, a, b, c}, n = Exponent[rad, x]; r = PolynomialReverse[rad, x, n]; {a, b} = {0, 1};
     Reap[Do[If[i == lim, Message[ContinuedFractionExpandPeriod::lim, lim]; Abort[]]; c = Normal[Series[a + b*Sqrt[r], {x, 0, n/2}]];
         If[Head[c] === Piecewise, c = SelectFirst[c[[1,All,1]], Not @* PossibleZeroQ, c[[2]]]; ]; If[i > 1 &&  !PossibleZeroQ[Coefficient[c, x, 0]], Break[],
          Sow[PolynomialReverse[c, x, n/2]]]; {a, b} = Simplify[(x^n*{a - c, -b})/((a - c)^2 - b^2*r)]; , {i, Infinity}]][[2,1]]];


(* ::Input:: *)
(*ContinuedFractionExpandPeriod[Sqrt[x^4+2x^2+4x+1],x]//RepeatedTiming*)
(*ContinuedFractionExpandPeriod[Sqrt[x^4+4x^3-6x^2+4x+1],x]//RepeatedTiming*)
(*ContinuedFractionExpandPeriod[Sqrt[x^8+2 x^7+7 x^6+6 x^5-x^4-10 x^3-6 x^2+1],x]//Short//RepeatedTiming*)
(*ContinuedFractionExpandPeriod[N[\[Sqrt](x+x^4 Root[-6075 - 405 # - 153 #^2 + #^3& , 2, 0]+x^3 Root[-5400 + 540 # - 90 #^2 + #^3& , 3, 0]+x^2 Root[-351 - 81 # - 9 #^2 + #^3& , 2, 0]),100],x]//RepeatedTiming*)


(* ::Subsection:: *)
(*FromContinuedFractionExpand*)


FromContinuedFractionExpand[list_List] := Fold[#2 + 1/#1 & , Reverse[list]];


(* ::Input:: *)
(*FromContinuedFractionExpand@ContinuedFractionExpandPeriod[Sqrt[x^4+4x^3-6x^2+4x+1],x]//RepeatedTiming*)
(*FromContinuedFractionExpand@ContinuedFractionExpandPeriod[Sqrt[x^8+2 x^7+7 x^6+6 x^5-x^4-10 x^3-6 x^2+1],x]//Short//RepeatedTiming*)


(* ::Section:: *)
(*Indefinite Integral*)


(* ::Subsection:: *)
(*IBP*)


Options[IBP] = {Assumptions -> $Assumptions};
IBP[u_, v_, x_Symbol] := Module[{c, r}, {c, r} = CoefficientSeparation[v*D[u, x], x]; u*v - c*Inactive[Integrate][r, x]];
IBP[f_, x_Symbol] := IBP[f, x, x];
IBP[u_, v_, {x_Symbol, a_, b_}, opts:OptionsPattern[]] := Module[{c, r, optLimit = PassOptions[IBP, Limit, opts]},
    {c, r} = CoefficientSeparation[v*D[u, x], x]; Limit[u*v, x -> b, optLimit] - Limit[u*v, x -> a, optLimit] - c*Inactive[Integrate][r, {x, a, b}]];
IBP[f_, {x_Symbol, a_, b_}, opts:OptionsPattern[]] := IBP[f, x, {x, a, b}, opts];


(* ::Input:: *)
(*IBP[a x^2+b x+c,Sin[\[Alpha] x],x]//RepeatedTiming*)
(*IBP[Sin[\[Alpha] Log[x]],{x,0,1}]//RepeatedTiming*)
(*IBP[Sin[\[Alpha] Log[x]],{x,0,1},Assumptions->\[Alpha]>0]//RepeatedTiming*)


(* ::Subsection:: *)
(*IBS*)


ibsPreferGroebner[expr_, x_Symbol] := Catch[RationalExpressionQ[expr /. Sqrt[a_] :> a /. (a_)^(b_) :> (If[ !FreeQ[b, x], Throw[False]]; a), x]];


(* ::Input:: *)
(*ibsPreferGroebner[{x,1/E^x,((1+x^3)^(1/a)+1)/(1+Sqrt[1+x^3])^b,((1+x^3)^(1/a)+1)/(1+Sqrt[1+x^3])^x},x]//RepeatedTiming*)


Options[IBS] = {Assumptions -> $Assumptions, Method -> Automatic};
IBS[f_, (ex_) == (et_), x_Symbol, t_Symbol, opts:OptionsPattern[]] /; FreeQ[ex, t] &&  !FreeQ[ex, x] && FreeQ[et, x] &&  !FreeQ[et, t] :=
   Module[{u, result, g, optMethod = OptionValue[Method]},
    result = If[ex === x, f /. x -> et, If[(optMethod === Automatic && ibsPreferGroebner[ex, x]) || optMethod === GroebnerBasis,
          First[SolveValues[Factor[GroebnerBasis[{ex == u, g*D[ex, x] == f}, {x, u}, {x}]] == 0, g]],
          First[IntegrateChangeVariables[Inactive[Integrate][f, x], u, u == ex, PassOptions[IBS, IntegrateChangeVariables, opts]]] /. C[_] -> 0] /. u -> et]*
       D[et, t]; result];
IBS[f_, (x_Symbol) == (et_), t_Symbol, opts:OptionsPattern[]] := IBS[f, x == et, x, t, opts];
IBS[f_, (ex_) == (t_Symbol), x_Symbol, opts:OptionsPattern[]] := IBS[f, ex == t, x, t, opts];
IBS[f_, (ex_) == (et_), opts:OptionsPattern[]] := IBS[f, ex == et, ExpressionMainVariable[ex], ExpressionMainVariable[et], opts];
IBS[f_, {a_, b_}, (ex_) == (et_), x_Symbol, t_Symbol, opts:OptionsPattern[]] /; FreeQ[ex, t] &&  !FreeQ[ex, x] && FreeQ[et, x] &&  !FreeQ[et, t] :=
   Module[{u, temp, result, newA, newB, c, r, optICV = PassOptions[IBS, IntegrateChangeVariables, opts]},
    temp = If[ex === x, Inactive[Integrate][f, {x, a, b}] /. x -> u, IntegrateChangeVariables[Inactive[Integrate][f, {x, a, b}], u, u == ex, optICV]];
     {result, {t, newA, newB}} = List @@ If[et === t, temp /. u -> t, IntegrateChangeVariables[temp, t, u == et, optICV]];
     {c, r} = CoefficientSeparation[result, t]; c*Inactive[Integrate][r, {t, newA, newB}]];
IBS[f_, {a_, b_}, (x_Symbol) == (et_), t_Symbol, opts:OptionsPattern[]] := IBS[f, {a, b}, x == et, x, t, opts];
IBS[f_, {a_, b_}, (ex_) == (t_Symbol), x_Symbol, opts:OptionsPattern[]] := IBS[f, {a, b}, ex == t, x, t, opts];
IBS[f_, {a_, b_}, (ex_) == (et_), opts:OptionsPattern[]] := IBS[f, {a, b}, ex == et, ExpressionMainVariable[ex], ExpressionMainVariable[et], opts];


(* ::Input:: *)
(*IBS[x^2,x==Sin[\[Theta]]]//RepeatedTiming*)
(*IBS[x^2,{0,1},2x==E^t]//RepeatedTiming*)
(*IBS[1/(1+E^x),E^x==Tan[t]/2]//RepeatedTiming*)
(*IBS[Sqrt[1-x^4]/(1+x^4),x/Sqrt[1-x^4]==t,Method->GroebnerBasis]//RepeatedTiming*)
(*IBS[Sqrt[1-x^4]/(1+x^4),x/Sqrt[1-x^4]==t,Method->IntegrateChangeVariables]//RepeatedTiming*)
(*IBS[(x+5)/ ((x^4+44x+51)^((2/3))),((x-1)(x+3))/(x^4+44x+51)^(2/3)==t^2]//RepeatedTiming*)


(* ::Subsection:: *)
(*IntegrateCF*)


Options[IntegrateCFImpl] = Options[IntegrateCF] = {WorkingPrecision -> Automatic, Evaluate -> False, Sequence @@ Options[ContinuedFractionExpandPeriod],
     Sequence @@ Options[PolynomialFit]};
IntegrateCFReplace /: MakeBoxes[IntegrateCFReplace[expr_, repl_], form_] :=
    (InterpretationBox[FrameBox[RowBox[{#1, "/.", #2}], RoundingRadius -> 5], expr /. repl] & ) @@ {MakeBoxes[expr, form], MakeBoxes[repl, form]};
IntegrateCFImpl[poly_, rad_, x_, opts:OptionsPattern[]] := Module[{prec = OptionValue[WorkingPrecision],
     opts1 = FilterRules[{opts}, Options[ContinuedFractionExpandPeriod]], opts2 = FilterRules[{opts}, Options[PolynomialFit]], r, g, p, q, alg, coef},
    If[prec === Automatic, prec = If[FreeQ[{poly, rad}, Root], Infinity, 100]]; r = N[rad, prec]; g = Exponent[r, x]/2 - 1;
     {p, q} = NumeratorDenominator[Together[FromContinuedFractionExpand[ContinuedFractionExpandPeriod[Sqrt[r], x, opts1]]]];
     alg = If[prec === Infinity, Cancel, PolynomialFit[#1, x, g, opts2] & ][D[p, x]/q]; coef = Coefficient[poly, x, g]/Coefficient[alg, x, g];
     If[prec === Infinity, Simplify, PolynomialRootApproximant[#1, x] & ][{coef, p, q, poly - coef*alg}]];
IntegrateCF[0, x_Symbol] := 0;
IntegrateCF[(poly_)/Sqrt[rad_], x_Symbol, opts:OptionsPattern[]] /; PolynomialQ[poly, x] && PolynomialQ[rad, x] && SquareFreeQ[rad, x] :=
   Module[{n, g}, n = Exponent[rad, x]; g = n/2 - 1; (#1*Log[#2 + #3*Sqrt[rad]] + IntegrateCF[#4/Sqrt[rad], x] & ) @@ IntegrateCFImpl[poly, rad, x, opts] /;
       !PossibleZeroQ[Coefficient[poly, x, g]]];
IntegrateCF[(rat_)/Sqrt[rad_], x_Symbol, opts:OptionsPattern[]] /;  !PolynomialQ[rat, x] && RationalExpressionQ[rat, x] && PolynomialQ[rad, x] &&
     SquareFreeQ[rad, x] := Module[{eval = OptionValue[Evaluate], nume, deno, n, g, alg, trans, coef, r},
    {nume, deno} = NumeratorDenominator[Together[rat]]; n = Exponent[rad, x]; g = Ceiling[n/2] - 1; {alg, trans} = {0, PolynomialQuotient[nume, deno, x]};
     Do[coef = Residue[rat, {x, y}]; r = Collect[Sum[x^(2*(g + 1) - k)*Coefficient[rad, x, k]*(1 + y*x)^k, {k, 0, n}], x];
       {alg, trans} += ({(-RootReduce[coef*#1])*If[eval, ReplaceAll, IntegrateCFReplace][Log[#2 + #3*Sqrt[r]], x -> 1/(x - y)],
           coef*Sum[Coefficient[#4, x, k]*(x - y)^(g - 1 - k), {k, 0, g - 1}]} & ) @@ IntegrateCFImpl[x^g, r, x, opts]; , {y, PolynomialRoots[deno, x]}];
     alg + IntegrateCF[RootReduce[Collect[trans, x]]/Sqrt[rad], x]];


(* ::Input:: *)
(*IntegrateCF[x/Sqrt[x^4+2x^2+4x+1],x]//RepeatedTiming*)
(*IntegrateCF[x^3/Sqrt[1-6 x^2-10 x^3-x^4+6 x^5+7 x^6+2 x^7+x^8],x]//Short//RepeatedTiming*)
(*IntegrateCF[x/(\[Sqrt](x+x^4 Root[-6075 - 405 # - 153 #^2 + #^3& , 2, 0]+x^3 Root[-5400 + 540 # - 90 #^2 + #^3& , 3, 0]+x^2 Root[-351 - 81 # - 9 #^2 + #^3& , 2, 0])),x]//Short//RepeatedTiming*)
(*IntegrateCF[(x^3+3x^2+9x-1)/(x^3-3x^2-9x-13) 1/Sqrt[x^3+3x-1],x,WorkingPrecision->100,Evaluate->True]//Short//RepeatedTiming*)
(*IntegrateCF[(3x+2)/(x^3+x^2-3x+1) 1/Sqrt[x+2x^2+2x^4-x^5],x,WorkingPrecision->100]//Short//RepeatedTiming*)


(* ::Section:: *)
(*Algebraic Curve*)


(* ::Subsection:: *)
(*IgusaClebschInvariants*)


IgusaClebschI2[poly_, x_Symbol] := Module[{a0, a1, a2, a3, a4, a5, a6}, {a0, a1, a2, a3, a4, a5, a6} = PadRight[CoefficientList[poly, x], 7];
     2*(3*a3^2 - 8*a2*a4 + 20*a1*a5 - 120*a0*a6)];
IgusaClebschI4[poly_, x_Symbol] := Module[{a0, a1, a2, a3, a4, a5, a6}, {a0, a1, a2, a3, a4, a5, a6} = PadRight[CoefficientList[poly, x], 7];
     4*(a2^2*a4^2 - 3*a1*a3*a4^2 + 12*a0*a4^3 - 3*a2^2*a3*a5 + 9*a1*a3^2*a5 + a1*a2*a4*a5 - 45*a0*a3*a4*a5 - 20*a1^2*a5^2 + 75*a0*a2*a5^2 + 12*a2^3*a6 -
       45*a1*a2*a3*a6 + 81*a0*a3^2*a6 + 75*a1^2*a4*a6 - 126*a0*a2*a4*a6 - 135*a0*a1*a5*a6 + 405*a0^2*a6^2)];
IgusaClebschI6[poly_, x_Symbol] := Module[{a0, a1, a2, a3, a4, a5, a6}, {a0, a1, a2, a3, a4, a5, a6} = PadRight[CoefficientList[poly, x], 7];
     -2*(-4*a2^2*a3^2*a4^2 + 12*a1*a3^3*a4^2 + 12*a2^3*a4^3 - 38*a1*a2*a3*a4^3 - 30*a0*a3^2*a4^3 + 18*a1^2*a4^4 + 80*a0*a2*a4^4 + 12*a2^2*a3^3*a5 -
       36*a1*a3^4*a5 - 38*a2^3*a3*a4*a5 + 119*a1*a2*a3^2*a4*a5 + 99*a0*a3^3*a4*a5 - 14*a1*a2^2*a4^2*a5 - 13*a1^2*a3*a4^2*a5 - 246*a0*a2*a3*a4^2*a5 -
       308*a0*a1*a4^3*a5 + 18*a2^4*a5^2 - 13*a1*a2^2*a3*a5^2 - 88*a1^2*a3^2*a5^2 - 165*a0*a2*a3^2*a5^2 - 32*a1^2*a2*a4*a5^2 + 320*a0*a2^2*a4*a5^2 +
       930*a0*a1*a3*a4*a5^2 + 450*a0^2*a4^2*a5^2 + 160*a1^3*a5^3 - 800*a0*a1*a2*a5^3 - 1125*a0^2*a3*a5^3 - 30*a2^3*a3^2*a6 + 99*a1*a2*a3^3*a6 - 81*a0*a3^4*a6 +
       80*a2^4*a4*a6 - 246*a1*a2^2*a3*a4*a6 - 165*a1^2*a3^2*a4*a6 + 234*a0*a2*a3^2*a4*a6 + 320*a1^2*a2*a4^2*a6 - 212*a0*a2^2*a4^2*a6 + 438*a0*a1*a3*a4^2*a6 +
       48*a0^2*a4^3*a6 - 308*a1*a2^3*a5*a6 + 930*a1^2*a2*a3*a5*a6 + 438*a0*a2^2*a3*a5*a6 - 909*a0*a1*a3^2*a5*a6 - 800*a1^3*a4*a5*a6 - 1736*a0*a1*a2*a4*a5*a6 -
       1530*a0^2*a3*a4*a5*a6 + 1120*a0*a1^2*a5^2*a6 + 9300*a0^2*a2*a5^2*a6 + 450*a1^2*a2^2*a6^2 + 48*a0*a2^3*a6^2 - 1125*a1^3*a3*a6^2 - 1530*a0*a1*a2*a3*a6^2 +
       5022*a0^2*a3^2*a6^2 + 9300*a0*a1^2*a4*a6^2 - 10332*a0^2*a2*a4*a6^2 - 29970*a0^2*a1*a5*a6^2 + 59940*a0^3*a6^3)];
IgusaClebschI10[poly_, x_Symbol] := If[Exponent[poly, x] == 5, LeadingCoefficient[poly, x]^2, 1]*Discriminant[poly, x];
IgusaClebschInvariants[poly_, x_Symbol] /; PolynomialQ[poly, x] && 5 <= Exponent[poly, x] <= 6 := {IgusaClebschI2[poly, x], IgusaClebschI4[poly, x],
    IgusaClebschI6[poly, x], IgusaClebschI10[poly, x]};


(* ::Input:: *)
(*IgusaClebschInvariants[{*)
(*(3 x^3+3 x^2+1) (4 x^3+4 x-1),*)
(*(x^3+420 x-5600) (x^3+42 x^2+1120),*)
(*x (1-x)(-7744+20247 x-16326 x^2+2527 x^3)*)
(*},x]//Column//RepeatedTiming*)


(* ::Subsection:: *)
(*EllipticIntegralTransformOrder*)


EllipticIntegralTransformOrder[poly_, x_Symbol] /; PolynomialQ[poly, x] && 5 <= Exponent[poly, x] <= 6 :=
   Module[{inv, solvable, r, s, \[Lambda]}, inv = IgusaClebschInvariants[poly, x]; solvable[equ_] := Length[NSolveValues[inv == equ, {r, s, \[Lambda]}, MaxRoots -> 1]] =!= 0;
     If[solvable[{((8*(r + 3*s))/r)*\[Lambda]^2, -4*(-1 + 3*r)*\[Lambda]^4, (-((4*(-2*r + 5*r^2 - 8*s + 6*r*s))/r))*\[Lambda]^6, 4*r*s*\[Lambda]^10}], Return[2]];
     If[solvable[{8*(-2 + 4*s + s^2)*\[Lambda]^2, -4*(-1 - 192*r + 4*s + 48*r*s - 6*s^2 + 4*s^3 - s^4)*\[Lambda]^4,
        8*(-3 - 320*r - 288*r^2 + 18*s + 792*r*s - 41*s^2 + 144*r*s^2 + 44*s^3 - 40*r*s^3 - 21*s^4 + 2*s^5 + s^6)*\[Lambda]^6, 16384*r^3*\[Lambda]^10}], Return[3]];
     If[solvable[{(-((2*(24*r^3 + 4*r^4 - 48*r^3*s + 2*r^4*s + 36*r^2*s^2 + 28*r^3*s^2 - 48*r^2*s^3 - 2*r^3*s^3 + 18*r*s^4 + 13*r^2*s^4 - 12*r*s^5 + 3*s^6))/
           (r^2*(-2*r + 2*r*s - s^2))))*\[Lambda]^2, (1/4)*(r^2 + 48*r*s + 4*r*s^2 + 24*s^3 + s^4)*\[Lambda]^4, (-(1/(16*r^2*(-2*r + 2*r*s - s^2))))*
         (208*r^5 + 12*r^6 + 3072*r^4*s + 480*r^5*s + 4*r^6*s - 5576*r^4*s^2 + 124*r^5*s^2 + 6144*r^3*s^3 + 3488*r^4*s^3 + 26*r^5*s^3 - 8612*r^3*s^4 -
          109*r^4*s^4 + 4608*r^2*s^5 + 3000*r^3*s^5 - 8*r^4*s^5 - 4294*r^2*s^6 - 16*r^3*s^6 + 1536*r*s^7 + 624*r^2*s^7 - 4*r^3*s^7 - 688*r*s^8 + 34*r^2*s^8 +
          192*s^9 - 32*r*s^9 + 8*s^10)*\[Lambda]^6, (-(1/256))*r^2*(-2*r + 2*r*s - s^2)*(2*r + s^2)*\[Lambda]^10}], Return[4]];
     If[solvable[{2*(3 - 6*r + r^2 - 6*s + 22*r*s - 12*r^2*s + s^2 + 20*r*s^2 + 4*r^2*s^2)*\[Lambda]^2, (1/4)*(r^4 + 20*r^3*s - 24*r^4*s + 198*r^2*s^2 - 392*r^3*s^2 +
          56*r^4*s^2 - 220*r*s^3 + 904*r^2*s^3 - 976*r^3*s^3 + 96*r^4*s^3 + s^4 - 8*r*s^4 + 24*r^2*s^4 - 32*r^3*s^4 + 16*r^4*s^4)*\[Lambda]^4,
        (1/8)*(4*r^4 - 8*r^5 + r^6 + 80*r^3*s - 264*r^4*s + 238*r^5*s - 36*r^6*s + 792*r^2*s^2 - 3312*r^3*s^2 + 4543*r^4*s^2 - 2228*r^5*s^2 + 364*r^6*s^2 -
          880*r*s^3 + 3792*r^2*s^3 - 1732*r^3*s^3 - 7152*r^4*s^3 + 6192*r^5*s^3 - 896*r^6*s^3 + 4*s^4 + 1720*r*s^4 - 10769*r^2*s^4 + 30368*r^3*s^4 -
          35208*r^4*s^4 + 10304*r^5*s^4 - 1616*r^6*s^4 - 8*s^5 - 378*r*s^5 - 3692*r^2*s^5 + 18544*r^3*s^5 - 17120*r^4*s^5 - 4128*r^5*s^5 + 64*r^6*s^5 + s^6 +
          20*r*s^6 - 196*r^2*s^6 + 608*r^3*s^6 - 784*r^4*s^6 + 320*r^5*s^6 + 64*r^6*s^6)*\[Lambda]^6, -16*r^7*(-1 + 2*r)^2*s^5*\[Lambda]^10}], Return[5]]; False];


(* ::Input:: *)
(*EllipticIntegralTransformOrder[{*)
(*x^5+x,*)
(*(2-x) (6-x) (-3+x) (-1+x) x,*)
(*(1+x) (-5+x^2) (-11-4 x+4 x^2),*)
(*(-5+x^2) (4 x^3+25 x^2+48 x+27),*)
(*(x^3+420 x-5600) (x^3+42 x^2+1120),*)
(*(3 x^3+3 x^2+1) (4 x^3+4 x-1),*)
(*(x-1) (4 x+5) (3 x^3-2 x^2-4 x+4),*)
(*x (1-x)(-7744+20247 x-16326 x^2+2527 x^3),*)
(*(x+2) (x^4-4 x^2+2)*)
(*},x]//RepeatedTiming*)


(* ::Section:: *)
(*Plot*)


(* ::Subsection:: *)
(*FastComplexPlot3D*)


Options[FastComplexPlot3D] = Join[{Mesh -> None, AxesLabel -> {Re, Im}, InterpolationOrder -> 0, WorkingPrecision -> MachinePrecision, Chop -> 10^(-10),
     DiscretePlot -> True}, Options[ListPlot3D]];
FastComplexPlot3D[fn_, {z_Symbol, zmin_, zmax_}, n_Integer, opts:OptionsPattern[]] /; n > 0 :=
   Module[{delta, prec, rmin, rmax, imin, imax, f, data, colorf, cnt, cur, colorfd, ticks}, delta = OptionValue[Chop]; prec = OptionValue[WorkingPrecision];
     {rmin, imin} = ReIm[N[zmin, prec]]; {rmax, imax} = ReIm[N[zmax, prec]]; f = Function[z, (If[NumericQ[#1], Chop[#1, delta], Indeterminate] & )[N[fn, prec]]];
     data = Quiet[Table[f[a + b*I], {a, rmin, rmax, (rmax - rmin)/n}, {b, imin, imax, (imax - imin)/n}]];
     colorf = Function[{x, y}, Hue[Arg[data[[Round[n*x + 1],Round[n*y + 1]]]]/(2*Pi), 0.75]]; cnt = 0;
     colorfd = Function[{x, y}, If[Mod[cnt++, 4] == 0, cur = data[[Round[n*x + 1],Round[n*y + 1]]]]; Hue[Arg[cur]/(2*Pi), 0.75]];
     ticks = Table[{(n*i)/4 + 1, (If[Abs[#1 - Round[#1]] < 0.01, Round[#1], #1] & )[Round[rmin + ((rmax - rmin)/4)*i, 0.01]]}, {i, 0, 4}];
     ListPlot3D[Map[Abs, Transpose[data], {2}], ColorFunction -> If[OptionValue[DiscretePlot], colorfd, colorf], Ticks -> {ticks, ticks, Automatic},
      PassOptions[FastComplexPlot3D, ListPlot3D, opts]]];


(* ::Input:: *)
(*{*)
(*FastComplexPlot3D[Sin[x],{x,-10-10I,10+10I},30],*)
(*ComplexPlot3D[Sin[x],{x,-10-10I,10+10I}]*)
(*}*)


End[];


EndPackage[];
