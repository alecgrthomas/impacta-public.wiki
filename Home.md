<div class="frontmatter">

<div class="keyword">

Computational ,Vlasov ,Fokker-Planck ,Laser ,Plasma , 41.60.-m ,02.70.-c
,41.75.Jv

</div>

</div>

# The Vlasov-Fokker-Planck equation and transport

# Impacta

To best model these nanosecond, small gradient scale length, hot
plasmas, the code Impacta has been developed. The code solves the
cartesian expanded VFP equation for the electrons using an implicit
scheme, with non-linear terms such as **E***f*<sub>0</sub> treated by
iteration of the matrix solution. The algorithm used for solving the
matrix equation is a routine from the *Portable, Extensible Toolkit for
Scientific Computation* (PETSc) . It is an evolution of the code Impact
, with a number of additions to the model. Most notably, the expansion
of the distribution, which in Impact is truncated after first order, has
been expanded to include second order
($\\underline{\\underline{{f}}}\_2$) terms. The code uses a two
dimensional cartesian spatial geometry.

The code uses an implicit finite difference algorithm to solve the
components of the expanded VFP equation, in addition to the Faraday and
the Ampère-Maxwell equations for the fields. Note that this is another
slight difference compared with Impact, where the magnetic field with
calculated explicitly. Impacta currently uses the Lorentz approximation
(valid for high Z ), whereby electron-electron (e-e) collisions are
neglected in the equation for *f*<sub>1</sub>. The term for electron-ion
(e-i) scattering is retained in all equations in the reduced form where
it is  ∝ 1/*v*<sup>3</sup>. The neutralizing ion background is now
mobile, via the hydrodynamic model introduced in , but including the
effect of the full pressure tensor in updating the ion velocity. The
inverse bremsstrahlung model has been extended to include the terms in
equation
<a href="#IBequation" data-reference-type="ref" data-reference="IBequation">[IBequation]</a>,
and the Weibel damping term described in the previous section has also
been optionally included. Absorption of laser energy is modelled using
the extended version of Langdon’s operator, described in section
<a href="#section:anisotropicBgen" data-reference-type="ref" data-reference="section:anisotropicBgen">[section:anisotropicBgen]</a>.

## The equations of <span class="smallcaps">Impacta</span> and the normalization scheme

The basic model of <span class="smallcaps">Impacta</span> is a finite
differenced Vlasov distribution of electrons coupled to a cold ion
fluid. Each term in the Cartesian tensor expansion of the electron
distribution function is a function of center-of-mass velocity magnitude
(i.e. speed) and
**v̂** = **ẑ**cos *θ* + **x̂**sin *θ*cos *ϕ* + **ŷ**sin *θ*sin *ϕ* is the
velocity unit vector, expressed relative the ion fluid velocity **U**,
so that the laboratory frame velocity
$\\mathbf{v}\_{\\rm lab} = \\mathbf{v}+\\mathbf{U}$. In the normalized
form of the equations used in the code, the first three of these coupled
equations and Maxwell’s equations are,
$$\\begin{aligned}
 \\frac{D\\tilde{f}\_0}{D\\tilde{t}} & + & 
        \\frac{\\tilde{v}}{3}\\tilde{\\nabla}\\cdot\\mathbf{\\tilde{f}}\_1 
            - \\frac{1}{3\\tilde{v}^2}\\frac{\\partial }{\\partial \\tilde{v}}\\left(
            \\tilde{v}^2\\mathbf{\\tilde{A}}\\cdot\\mathbf{\\tilde{f}}\_1\\right)
        = \\frac{1}{Z\_0\\tilde{v}^2}\\:\\frac{\\partial }{\\partial \\tilde{v}}\\left\[
            \\tilde{C}(\\tilde{f}\_0)\\tilde{f}\_0 +
            \\tilde{D}(\\tilde{f}\_0)\\frac{\\partial \\tilde{f}\_0}{\\partial \\tilde{v}}\\right\] \\;,
        \\label{eqn:f0} \\\\
 \\frac{D\\mathbf{\\tilde{f}}\_1}{D\\tilde{t}}
              & + & \\tilde{v}\\tilde{\\nabla}\\tilde{f}\_0 
            - \\mathbf{\\tilde{A}}\\frac{\\partial \\tilde{f}\_0}{\\partial \\tilde{v}} 
        -  \\mathbf{\\tilde{{\\omega}}}\\times\\mathbf{\\tilde{f}}\_1
                + \\left\[\\frac{2}{5}\\tilde{v}\\:\\tilde{\\nabla}\\cdot\\underline{\\underline{{\\tilde{f}}}}\_2 - 
            \\frac{2}{5\\tilde{v}^3}\\:\\frac{\\partial }{\\partial \\tilde{v}}
            \\left(\\tilde{v}^3\\mathbf{\\tilde{A}}\\cdot\\underline{\\underline{{\\tilde{f}}}}\_2\\right)\\right\]\\nonumber\\\\
        &=& -\\frac{\\tilde{Z}^2\\tilde{n}\_i}{\\tilde{v}^3}\\mathbf{\\tilde{f}}\_1 + 
            \\tilde{C}\_{ee1}(\\tilde{f}\_0,\\mathbf{\\tilde{f}}\_1) \\;,
        \\label{eqn:f1} \\\\
\\Bigg\[\\frac{D\\underline{\\underline{{\\tilde{f}}}}\_2}{D\\tilde{t}}
        & + & \\tilde{v}\\left(\\tilde{\\nabla}{\\underline{\\underline{{\\mathbb{I}}}}}-\\frac{1}{3}\\underline{\\underline{{\\mathbb{I}}}}\\tilde{\\nabla}\\right)
        \\cdot\\mathbf{\\tilde{f}}\_1 
         -\\tilde{v}\\left(\\mathbf{\\tilde{A}}\\,\\underline{\\underline{{\\mathbb{I}}}}-\\frac{1}{3}\\underline{\\underline{{\\mathbb{I}}}}\\,\\mathbf{\\tilde{A}}\\right)
        \\cdot\\frac{\\partial }{\\partial \\tilde{v}}\\left({\\mathbf{\\tilde{f}}\_1/\\tilde{v}}\\right)
        -  2\\mathbf{\\tilde{{\\omega}}}\\times\\underline{\\underline{{\\tilde{f}}}}\_2 \\nonumber\\\\
                &+& {\\mathcal{O}}(f\_3)
        +3\\frac{\\tilde{Z}^2\\tilde{n}\_i}{\\tilde{v}^3}\\underline{\\underline{{\\tilde{f}}}}\_2\\Bigg\]\_2
    =\\tilde{C}\_{ee2}(\\tilde{f}\_0,\\mathbf{\\tilde{f}}\_1,\\underline{\\underline{{\\tilde{f}}}}\_2) \\;,
        \\label{eqn:f2} \\\\
  \\tilde{\\nabla} & \\times & \\mathbf{\\tilde{{\\omega}}} =
     \\left(\\frac{1}{\\tilde{\\delta}\_c}\\right)^2\\mathbf{\\tilde{j}} +
         \\left(\\frac{1}{\\tilde{c}}\\right)^2 \\frac{\\partial \\mathbf{\\tilde{E}}}{\\partial \\tilde{t}}
    \\label{eqn:Ampere} \\;\\;, \\\\
  \\tilde{\\nabla} & \\times & \\mathbf{\\tilde{E}}  = 
     -\\frac{\\partial \\mathbf{\\tilde{{\\omega}}}}{\\partial \\tilde{t}}
    \\label{eqn:Faraday} \\;\\;.\\end{aligned}$$
where \[ \]<sub>*l*</sub> denotes the summation of all permutations and
division by *l*. The convective derivative is defined in terms of the
ion fluid velocity as:
$$\\begin{aligned}
\\frac{D}{D\\tilde{t}} = \\frac{\\partial}{\\partial\\tilde{t}}+\\mathbf{\\tilde{U}}\\cdot\\tilde{\\nabla}\\;,\\end{aligned}$$
and the transformed electric field is given by:
$$\\begin{aligned}
\\mathbf{\\tilde{A}} = \\mathbf{\\tilde{E}}+\\mathbf{\\tilde{U}}\\times\\mathbf{\\tilde{{\\omega}}}-\\frac{D\\mathbf{\\tilde{U}}}{D\\tilde{t}}\\;,\\end{aligned}$$

This ion model is a reduced version of the model developed by Ridgers ,
however, the ion model is extended to $\\underline{\\underline{{f}}}\_2$
by inclusion of the corrections in the
$\\underline{\\underline{{f}}}\_2$ equation. Note that the first term on
the right hand side of
(<a href="#eqn:f1" data-reference-type="ref" data-reference="eqn:f1">[eqn:f1]</a>)
and last term on the left hand side of
(<a href="#eqn:f2" data-reference-type="ref" data-reference="eqn:f2">[eqn:f2]</a>)
correspond to *e*–*i* collisions. In un-normalized form, the former is
 − *ν*<sub>*e**i*</sub>**f**<sub>1</sub> where
*ν*<sub>*e**i*</sub> = *Y* *Z*<sup>2</sup>*n*<sub>*i*</sub>/*v*<sup>3</sup> ln *Λ*<sub>*e**i*</sub>
is the *e*–*i* angular scattering frequency for an electron with speed
*v*,
*Y* = 4*π*(*e*<sup>2</sup>/4*π**ϵ*<sub>0</sub>*m*<sub>*e*</sub>)<sup>2</sup>,
and ln *Λ*<sub>*e**i*</sub> the Coulomb logarithm for *e*–*i*
scattering. This assumes that the ions are cold so that their thermal
velocity spread is much less than the electron speed appearing in
*ν*<sub>*e**i*</sub>. The Rosenbluth coefficients *C*(*f*<sub>0</sub>)
and *D*(*f*<sub>0</sub>) are
$$\\begin{aligned}
  \\tilde{C}(\\tilde{v},\\mathbf{\\tilde{r}},\\tilde{t}) & = &  4\\pi\\int\_0^{\\tilde{v}}
    \\tilde{f}\_0(\\tilde{u},\\mathbf{\\tilde{r}},\\tilde{t})\\tilde{u}^2d\\tilde{u}
    \\;\\;,
    \\label{eqn:f0-drag-coef} \\\\
  \\tilde{D}(\\tilde{v},\\mathbf{\\tilde{r}},\\tilde{t}) & = &  \\frac{4\\pi}{\\tilde{v}}
    \\int\_0^{\\tilde{v}} \\tilde{u}^2
    \\left\\{\\int\_{\\tilde{u}}^\\infty\\tilde{f}\_0(\\tilde{w},\\mathbf{\\tilde{r}},\\tilde{t})
    \\tilde{w}d\\tilde{w}\\right\\}d\\tilde{u}
    \\label{eqn:f0-diff-coef} \\;\\;.\\end{aligned}$$
Note that the *e*–*e* collision terms *C̃*<sub>*e**e*1</sub> and
*C̃*<sub>*e**e*1</sub> are nonlinear, integro-differential operators
involving *f*<sub>0</sub>, **f**<sub>1</sub> and
$\\underline{\\underline{{f}}}\_2$ that are reminiscent of the right
hand side of
(<a href="#eqn:f0" data-reference-type="ref" data-reference="eqn:f0">[eqn:f0]</a>)
but more involved. Even the *e*–*e* FP term appearing in
(<a href="#eqn:f0" data-reference-type="ref" data-reference="eqn:f0">[eqn:f0]</a>)
is somewhat of a simplification.

The normalisation scheme used involves normalizing quantities with
respect to characteristic values for a ‘reference material’ with
electron temperature *T*<sub>*e*0</sub>, ion number density
*n*<sub>*i*0</sub>, ionization number *Z*<sub>0</sub> and electron
number density *n*<sub>*e*0</sub> = *Z*<sub>0</sub>*n*<sub>*i*0</sub>.
Velocity/speed is normalized to the electron thermal speed corresponding
to *T*<sub>*e*0</sub> defined as $v\_n=\\sqrt{2k\_bT\_{e0}/m\_e}$, time
is normalized to the electron-ion 90<sup>*o*</sup> scattering time
*τ*<sub>*n*</sub> = *v*<sub>*n*</sub><sup>3</sup>/(*Y* *Z*<sub>0</sub><sup>2</sup>*n*<sub>*i*0</sub>ln *λ*<sub>*e**i*0</sub>)
for a thermal electron moving through the reference material and length
is normalized to the thermal *e*–*i* mean-free-path which is
*λ*<sub>*n*</sub> = *v*<sub>*n*</sub> *τ*<sub>*n*</sub>. The
collisionless skin depth *δ*<sub>*c*</sub> appearing in Ampère-Maxwells’
equation is that for a plasma density of *n*<sub>*e*0</sub>. The full
set of normalizations is *ṽ* = *v*/*v*<sub>*n*</sub>,
*t̃* = *t*/*τ*<sub>*n*</sub>, *x̃* = *t*/*λ*<sub>*n*</sub>,
$\\tilde{\\nabla}=\\lambda\_n\\,\\nabla$, etc.,
*f̃*<sub>*p*</sub> = *f*<sub>*p*</sub>/(*n*<sub>*e**o*</sub> *v*<sub>*n*</sub><sup>3</sup>),
*Ẽ* = (*e**E*/*m*<sub>*e*</sub>)/(*λ*<sub>*n*</sub>*τ*<sub>*n*</sub><sup> − 2</sup>),
*ω̃* = (*e* *B*/*m*<sub>*e*</sub>)*τ*<sub>*n*</sub>,
*Z̃* = *Z*/*Z*<sub>0</sub>, and
*ñ*<sub>*e*</sub> = *n*<sub>*e*</sub>/*n*<sub>*e**o*</sub>. For the
other macroscopic quantities one gets
*j̃* = *j*/(*e* *n*<sub>*e*0</sub> *v*<sub>*n*</sub>),
*q̃* = *q*/(*m*<sub>*e*</sub>*v*<sub>*n*</sub><sup>3</sup> *n*<sub>*e*0</sub>),
*Ũ* = *U*<sub>*e*</sub>/(*m*<sub>*e*</sub>*v*<sub>*n*</sub><sup>2</sup> *n*<sub>*e*0</sub>),
and *T̃* = *T*<sub>*e*</sub>/*T*<sub>*e*0</sub>. Note that the
normalization in <span class="smallcaps">Impacta</span> differs from
<span class="smallcaps">Impact</span> , where temperature is normalized
to 2*T*<sub>*e*0</sub>. The *local*, Maxwellian-distribution averaged
*e-i* collision time $\\overline{\\tau}$ is frequently used in the
literature (e.g. ). This is related to the ‘global’ normalizing
collision time *τ*<sub>*n*</sub> by the relation
$\\overline{\\tau}=(3\\sqrt{\\pi}/4)\\tau\_n\\tilde{v}^3\_T/(\\tilde{Z}^2\\tilde{n}\_i\\ln\\Lambda\_{ei}/\\ln\\Lambda\_{ei0})$
where $\\tilde{v}\_T=\\sqrt{T\_e/T\_{e0}}$ is the local, thermal
velocity. So $\\overline{\\tau}$ is adjusted to the local plasma
conditions.

## Ion hydrodynamic model

### The equations of motion and normalization

The code uses a hydrodynamic ion model, with continuity and momentum
equations for the ions:
$$\\begin{aligned}
&&\\frac{\\partial\\tilde{n}\_i}{\\partial\\tilde{t}}+\\tilde{\\nabla}\\cdot\\left(\\tilde{n}\_i\\mathbf{\\tilde{U}}\\right)=0\\;,\\\\
&&\\frac{{M}\_i}{Z\_0m\_e} \\tilde{n}\_i\\left(\\frac{\\partial\\mathbf{\\tilde{U}}}{\\partial\\tilde{t}}+ \\mathbf{\\tilde{U}}\\cdot\\tilde{\\nabla}\\mathbf{\\tilde{U}}\\right)
=\\left(\\tilde{Z}\\tilde{n}\_i-\\tilde{n}\_e\\right)\\mathbf{\\tilde{E}}
+\\mathbf{\\tilde{j}}\\times\\mathbf{\\tilde{\\omega}}-\\tilde{\\nabla}\\cdot\\left(\\tilde{p}\_e\\underline{\\underline{{\\mathbb{I}}}}+\\underline{\\underline{{\\tilde{\\Pi}}}}\\right)\\;,\\label{ionveqn}\\end{aligned}$$
where the additional set of normalizations in the hydrodynamic equations
is
*ñ*<sub>*i*</sub> = *Z*<sub>0</sub>*n*<sub>*i*</sub>/*n*<sub>*e*0</sub>,
**Ũ** = **U**/*v*<sub>*n*</sub>, and
$\\underline{\\underline{{\\tilde{\\Pi}}}} = \\underline{\\underline{{{\\Pi}}}}/(m\_ev\_n^2\\,n\_{e0})$.
*M*<sub>*i*</sub> is the mass of the ion species.

## Numerical form of the equations

In the following section we will delineate the finite difference forms
of the equations listed in section
<a href="#eqnsection" data-reference-type="ref" data-reference="eqnsection">2.1</a>.
In this section, and for the rest of the paper, for convenience the
tildes are dropped from the normalized quantities throughout. The
equations are differenced over a volume of the *x*, *y*, *v* phase-space
deﬁned over *x*<sub>*m**i**n*</sub> ≤ *x* ≤ *x*<sub>*m**a**x*</sub>,
*y*<sub>*m**i**n*</sub> ≤ *y* ≤ *y*<sub>*m**a**x*</sub> and
*x*<sub>*m**i**n*</sub> ≤ *x* ≤ *x*<sub>*m**a**x*</sub>. This
computational domain is divided up into
*n*<sub>*x*</sub> × *n*<sub>*y*</sub> × *n*<sub>*v*</sub> cells. The
notation used is that for a function of discretized space, velocity and
time variables $x\_i = \\sum\_{a=0}^i\\Delta x\_a$,
$y\_j =\\sum\_{b=0}^j\\Delta y\_b$, $v\_k = \\sum\_{c=0}^k\\Delta v\_c$
and $t\_n = \\sum\_{d=0}^n\\Delta t\_d$, the finite difference notation
for a function
*f*(*x*<sub>*i*</sub>, *y*<sub>*j*</sub>, *v*<sub>*k*</sub>, *t*<sub>*n*</sub>) ≡ *f*<sub>*i*, *j*, *k*</sub><sup>*n*</sup>.
Alternatively, functions of time and space only will be denoted like
*f*<sub>*i*, *j*</sub><sup>*n*</sup>. Although non-uniform gridding is
used for space and velocity space in the code, the timestep is fixed at
a constant *Δ**t*.

### The finite difference versions of the electron kinetic equations

The electron kinetic equations are finite differenced as follows. The
equation for *f*<sub>0</sub>
(<a href="#eqn:f0" data-reference-type="ref" data-reference="eqn:f0">[eqn:f0]</a>)
in finite difference form is:
$$\\begin{aligned}
&\\left(\\frac{1}{\\Delta t}+ \\mathbf{U}^n\\cdot\\nabla\\right){{f\_0}^{n+1,l+1}}
+\\frac{{v}}{3}{\\nabla}\\cdot{\\mathbf{{f}}\_1}^{n+1,l+1}
  - \\frac{1}{3{v}^2}\\frac{\\partial }{\\partial {v}}\\left({v}^2\\mathbf{{E}}^{n+1}\\cdot{\\mathbf{{f}}\_1}^{n+1,l}\\right)
-\\left\[C\_{ee0}+H\\right\]^{n+1}\\nonumber\\\\
%-\\frac{1}{3{v\_k}^2}\\vect{{E}}\_{i,j}^{n+1}\\cdot\\left\[\\frac{{\\vect{{f}}\_1}\_{i,j,k+1}^{n+1}({v\_{k+1}})^2-{\\vect{{f}}\_1}\_{i,j,k-1}^{n+1}({v\_{k-1}})^2}{\\Delta v\_{k+1} +\\Delta v\_{k-1}}\\right\]
%-\\frac{1}{Z\_0{v\_k}^2}\\:\\pd{}{{v\_k}}\\left\[{C}({f}\_0){f}\_0 +{D}({f}\_0)\\pd{{f}\_0}{{v\_k}}\\right\] 
&=\\frac{{f\_0}}{\\Delta t}^{n}
 + \\frac{1}{3{v}^2}\\left\[\\mathbf{{U}}^n\\times\\mathbf{\\omega}^n-\\left(\\frac{D\\mathbf{{U}}}{D{t}}\\right)^n\\right\]\\cdot\\frac{\\partial }{\\partial {v}}\\left({v}^2{\\mathbf{{f}}\_1}^{n}\\right)
\\;,\\end{aligned}$$
where *C*<sub>*e**e*0</sub> and *H* are the electron-electron collision
and inverse bremsstrahlung heating operators described in . The equation
for **f**<sub>1</sub>
(<a href="#eqn:f1" data-reference-type="ref" data-reference="eqn:f1">[eqn:f1]</a>)
is:
$$\\begin{aligned}
&\\left(\\frac{1}{\\Delta t}+ \\mathbf{U}^n\\cdot\\nabla\\right){{\\mathbf{f}\_1}^{n+1,l+1}}
             +{v}{\\nabla}{{f}\_0}^{n+1,l+1}
            - \\mathbf{{E}}^{n+1}\\frac{\\partial {{f}\_0}}{\\partial {v}} ^{n+1,l}
        -  \\mathbf{{{\\omega}}}^{n+1}\\times{\\mathbf{{f}}\_1}^{n+1,l}\\nonumber\\\\
                &+ \\left\[\\frac{2}{5}{v}\\:{\\nabla}\\cdot{\\underline{\\underline{{{f}}}}\_2}^{n+1,l+1} - 
            \\frac{2}{5{v}^3}\\:\\frac{\\partial }{\\partial {v}}
            \\left({v}^3\\mathbf{{E}}^{n+1}\\cdot{\\underline{\\underline{{{f}}}}\_2}^{n+1,l}\\right)\\right\]
            -\\frac{{Z}^2{n}\_i}{{v}^3}{\\mathbf{{f}}\_1}^{n+1,l+1} \\nonumber\\\\
        &=  \\frac{{\\mathbf{f}\_1}}{\\Delta t}^{n}  + \\left\[\\mathbf{{U}}^n\\times\\mathbf{\\omega}^n-\\left(\\frac{D\\mathbf{{U}}}{D{t}}\\right)^n\\right\]\\cdot\\left\[\\underline{\\underline{{\\mathbb{I}}}}\\frac{\\partial {{f}\_0}}{\\partial {v}} ^{n}+ \\frac{2}{5{v}^3}\\:\\frac{\\partial }{\\partial {v}}
            \\left({v}^3{\\underline{\\underline{{{f}}}}\_2}^{n}\\right)\\right\]\\;.
        \\label{eqn:f1\_num} \\end{aligned}$$
The equation for $\\underline{\\underline{{f}}}\_2$
(<a href="#eqn:f2" data-reference-type="ref" data-reference="eqn:f2">[eqn:f2]</a>)
is:
$$\\begin{aligned}
&\\Bigg\[\\left(\\frac{1}{\\Delta t}+ \\mathbf{U}^n\\cdot\\nabla\\right){{\\underline{\\underline{{f}}}\_2}^{n+1,l+1}}
         +  {v}\\left({\\nabla}{\\underline{\\underline{{\\mathbb{I}}}}}-\\frac{1}{3}\\underline{\\underline{{\\mathbb{I}}}}{\\nabla}\\right)
        \\cdot{\\mathbf{{f}}\_1}^{n+1,l+1}\\nonumber\\\\
         &-{v}\\left(\\mathbf{{E}}^{n+1}\\,\\underline{\\underline{{\\mathbb{I}}}}-\\frac{1}{3}\\underline{\\underline{{\\mathbb{I}}}}\\,\\mathbf{{E}}^{n+1}\\right)
        \\cdot\\frac{\\partial }{\\partial {v}}\\left(\\frac{{\\mathbf{f}\_1}}{v}^{n+1,l}\\right)
        -  2\\mathbf{{{\\omega}}}^{n}\\times{\\underline{\\underline{{{f}}}}\_2}^{n+1,l+1} 
           +3\\frac{{Z}^2{n}\_i}{{v}^3}{\\underline{\\underline{{{f}}}}\_2}^{n+1,l+1} +{\\underline{\\underline{{H}}}\_2}^{n+1} \\nonumber\\\\
    &=\\frac{{\\underline{\\underline{{f}}}\_2}}{\\Delta t}^{n} 
    +{v}\\left(\\left\[\\mathbf{{U}}^n\\times\\mathbf{\\omega}^n-\\left(\\frac{D\\mathbf{{U}}}{D{t}}\\right)^n\\right\]\\,\\underline{\\underline{{\\mathbb{I}}}}-\\frac{1}{3}\\underline{\\underline{{\\mathbb{I}}}}\\,\\left\[\\mathbf{{U}}^n\\times\\mathbf{\\omega}^n-\\left(\\frac{D\\mathbf{{U}}}{D{t}}\\right)^n\\right\]\\right)
        \\cdot\\frac{\\partial }{\\partial {v}}\\left(\\frac{{\\mathbf{f}\_1}}{v}^{n}\\right)\\Bigg\]\_2\\;,
        \\label{eqn:f2\_num} \\end{aligned}$$
where $\\underline{\\underline{{\\mathbb{I}}}}$ is the identity (unit)
tensor and as before, \[ \]<sub>*l*</sub> denotes the summation of all
permutations and division by *l*. The operator
$\\underline{\\underline{{H}}}\_2$ is a new version of Langdon’s heating
operator to describe the effect of inverse bremsstrahlung on
$\\underline{\\underline{{f}}}\_2$, this is described in a later
section. Although in principle they could be added implicitly to the
solver, for simplicity the terms due to the hydrodynamic solver are
differenced completely explicitly except the convective derivative. The
corrections due to the hydro-motion to the electric field include:
$$\\begin{aligned}
\\left(\\frac{D\\mathbf{{U}}}{D{t}}\\right)^n  = 
\\frac{\\alpha}{n\_i}\\left\[\\left(Z\_{i,j}^n(n\_i)\_{i,j}^n-(n\_e)\_{i,j}^n\\right)\\mathbf{E}\_{i,j}^{n}
+\\mathbf{j}\_{i,j}^n\\times\\mathbf{\\omega}\_{i,j}^{n} 
- \\nabla\_{i,j} \\left(({p}\_e)\_{i,j}^n\\underline{\\underline{{\\mathbb{I}}}}+\\underline{\\underline{{\\Pi}}}\_{i,j}^n\\right)\\right\]\\;,\\end{aligned}$$

To describe the spatial and velocity space differencing of each of the
terms in all these equations is unnecessary in this case, because the
same scheme is chosen throughout. Center differencing is used for both
velocity grid and spatial grid derivatives. As was discussed in
reference , center differencing of the velocity space turns out to be
stable in this scheme. Velocity derivatives and integrals in <span
class="smallcaps">Impacta</span>, i.e. finite differences and summations
involving *v*<sub>*k*</sub>, are similar to those in <span
class="smallcaps">Impact</span>, and so the reader is also referred to
reference . All the derivatives with respect to velocity used in the
code are of the form:
$$\\begin{aligned}
\\frac{\\partial}{\\partial v} \\left(v^m f\_s\\right) \\equiv \\frac{{v\_k}^m f\_{i,j,k+1}^n-{v\_k}^m f\_{i,j,k-1}^n}{\\Delta v\_{k+1}+\\Delta v\_{k-1}}\\;.\\end{aligned}$$
One major difference with the placement of simulation quantities
compared with <span class="smallcaps">Impact</span> is that in <span
class="smallcaps">Impacta</span>, everything is cell-centered. This
results in a slight loss in accuracy (center-differencing of spatial
derivatives now gives  ∼ (2*Δ*)<sup>2</sup> accuracy instead of
 ∼ *Δ*<sup>2</sup> accuracy due to the loss of quantites defined at
*i* + 1/2 and *i* − 1/2) for the compensation of simplicity of indexing,
which for the very complex $\\underline{\\underline{{f}}}\_2$ equation
is convenient. In addition, it greatly simplifies the spatial gradient
terms, which are all defined as:
$$\\begin{aligned}
\\left(\\frac{\\partial f}{\\partial x}\\right)\_{i,j,k}^n \\equiv \\frac{f\_{i+1,j,k}^n-f\_{i-1,j,k}^n}{2\\Delta x\_i}\\;,\\\\
\\left(\\frac{\\partial f}{\\partial y}\\right)\_{i,j,k}^n \\equiv \\frac{f\_{i,j+1,k}^n-f\_{i,j-1,k}^n}{2\\Delta y\_j}\\;.\\end{aligned}$$
Other spatial operators including divergence, curl and gradient are all
formed by the logical linear combination of the finite difference
operators. Because all the spatial derivatives in all the equations used
are basically in divergence form, it is easy to demonstrate the
conservation properties of this differencing scheme, by summing up over
the domain, there is complete cancellation except at the boundaries. For
periodic or reflecting boundaries therefore, the spatial derivatives are
conservative. Although the center differencing works in most cases, it
can be susceptible to a *checkerboard instability*, since the grid
points are decoupled from their derivatives, we could add an arbitrarily
large “checkerboard pattern” and not influence the numerical solution .
This is mitigated by introduction of numerical diffusion by a 5-point
smoothing stencil on the previous step of the time derivative of the
vector terms (**E** and **f**<sub>1</sub>) in the following fashion:
$$\\frac{f\_{i,j,k}^{n+1}-f\_{i,j,k}^{n}}{\\Delta t} \\rightarrow
 \\frac{f\_{i,j,k}^{n+1}-\\alpha f\_{i,j,k}^{n}}{\\Delta t}-\\frac{(1-\\alpha)}{4\\Delta t}\\left(f\_{i+1,j,k}^{n}+f\_{i-1,j,k}^{n}+f\_{i,j+1,k}^{n}+f\_{i,j-1,k}^{n}\\right)\\;,$$
where *α* is an adjustable parameter, typically chosen to be less than
1/2. If *α* = 0, this is equivalent to Lax’s method . This introduces a
numerical diffusion term with a diffusion coefficient
(1 − *α*)(*Δ**x*<sup>2</sup> + *Δ**y*<sup>2</sup>)/8*Δ**t*.

### The finite difference versions of the ion hydrodynamic equations

The finite differenced form of the equations used in <span
class="smallcaps">Impacta</span> for the hydrodynamics are explicit,
because of the separation of timescales between electrons and ions due
to their mass difference. The ion velocity equation, equation
<a href="#ionveqn" data-reference-type="ref" data-reference="ionveqn">[ionveqn]</a>,
is pushed via a two step algorithm . Firstly the effects of thermal and
magnetic pressure are accounted for:
$$\\begin{aligned}
\\mathbf{U}\_{i,j}^{n\\star} = \\mathbf{U}\_{i,j}^{n} 
+ \\Delta t\\frac{\\alpha}{n\_i}\\left\[\\left(Z\_{i,j}^n(n\_i)\_{i,j}^n-(n\_e)\_{i,j}^n\\right)\\mathbf{E}\_{i,j}^{n}
+\\mathbf{j}\_{i,j}^n\\times\\mathbf{\\omega}\_{i,j}^{n} 
- \\nabla\_{i,j} \\left(({p}\_e)\_{i,j}^n\\underline{\\underline{{\\mathbb{I}}}}+\\underline{\\underline{{\\Pi}}}\_{i,j}^n\\right)\\right\]\\;,\\end{aligned}$$
where *α* = *Z*<sub>0</sub>*m*<sub>*e*</sub>/*M*<sub>*i*</sub>. Next the
plasma is advected with the bulk flow velocity:
$$\\begin{aligned}
\\mathbf{U}\_{i,j}^{n+1} = \\mathbf{U}\_{i,j}^{n\\star} 
-\\Delta t \\mathbf{U}\_{i,j}^{n\\star}\\cdot\\nabla\_{i,j} \\mathbf{U}\_{i,j}^{n\\star}\\;,\\end{aligned}$$

## Weibel damping – inclusion of *f*<sub>3</sub>

To damp Weibel growth of very short wavelengths, we can include
diffusion of anisotropic pressure. The simplified form of the
*f*<sub>3</sub> equation is:
$$\\underline{\\underline{\\underline{f}}}\_3= -\\frac{v^4}{6n\_iZ^2}\\left\[\\nabla\\underline{\\underline{{f}}}\_2-\\frac{2}{5}\\underline{\\underline{{I}}}\\nabla\\cdot\\underline{\\underline{{f}}}\_2\\right\]\_3\\;,$$
The *f*<sub>3</sub> term in the *f*<sub>2</sub> equation is:
$$\\frac{\\partial \\underline{\\underline{{f}}}\_2}{\\partial t} = \\frac{3}{7}v\\nabla\\cdot\\underline{\\underline{\\underline{f}}}\_3\\;,$$
Substituting these into each other, and ignoring gradients in density or
Z, the diffusion of *f*<sub>2</sub> can be expressed as:
$$\\frac{\\partial \\underline{\\underline{{f}}}\_2}{\\partial t} = -\\frac{1}{42n\_iZ^2}v^5\\left(\\nabla^2\\underline{\\underline{{f}}}\_2+\\frac{6}{5}\\left\[\\nabla\\nabla\\cdot\\underline{\\underline{{f}}}\_2\\right\]\_2-\\frac{2}{5}\\underline{\\underline{{I}}}\\nabla\\cdot\\left\\{\\nabla\\cdot\\underline{\\underline{{f}}}\_2\\right\\}\\right)$$
This term represents diffusion of anisotropic pressure.

## Inverse bremsstrahlung heating operator extended to *f*<sub>2</sub>

Langdon formulated an expression describing inverse bremsstrahlung
heating by analyzing the first order cycle-averaged effect of an
oscillating electric field on electrons in the presence of collisions
with ions, resulting in an isotropic heating and distortion of the
distribution function. The oscillating distribution also affects
anisotropic pressure , and since <span class="smallcaps">Impacta</span>
includes $\\underline{\\underline{{f}}}\_2$, we need to include this
into the model. Here we follow a similar approach to Langdon: The
Vlasov-Fokker-Planck equation equation for **f**<sub>1</sub>, making the
approximation that electron inertia, $\\underline{\\underline{{f}}}\_2$,
magnetic fields *ω*<sub>*B*</sub> and gradients in *f*<sub>0</sub> are
small leads to:
$$\\frac{\\partial \\mathbf{f}\_1}{\\partial t} = \\mathbf{E}\\frac{\\partial}{\\partial v}f\_0 - \\frac{n\_iZ^2}{v^3}\\mathbf{f}\_1\\;,
\\label{f1eqn:IB}$$
Ignoring electron-electron collisions, under the same assumptions the
equation for *f*<sub>0</sub> is:
$$\\frac{\\partial f\_0}{\\partial t} = \\frac{\\mathbf{E}}{3v^2}\\cdot\\frac{\\partial}{\\partial v}(v^2\\mathbf{f}\_1)\\;,$$
So although the time average over the fast oscillations of the electric
field will yield a zero **f**<sub>1</sub>, **E** ⋅ **f**<sub>1</sub>
will be non-zero and therefore lead to a heating of the distribution.
Equation
<a href="#f1eqn:IB" data-reference-type="ref" data-reference="f1eqn:IB">[f1eqn:IB]</a>
can be analyzed for laser fields oscillations at frequency *ω*:
$$\\mathbf{f}\_1= \\frac{\\mathbf{E}}{\\left(i\\omega+ \\frac{n\_iZ^2}{v^3}\\right)}\\frac{\\partial}{\\partial v}f\_0\\;,
\\label{f1eqn}$$
the real part of which is
$$\\frac{1}{2}(\\mathbf{f}\_1+\\mathbf{f}\_1^\*) = \\frac{\\mathbf{E}}{2}\\left\[\\frac{1}{\\left(i\\omega+ \\frac{n\_iZ^2}{v^3}\\right)}+\\frac{1}{\\left(-i\\omega+ \\frac{n\_iZ^2}{v^3}\\right)}\\right\]\\frac{\\partial}{\\partial v}f\_0\\nonumber\\\\
=\\frac{n\_iZ^2\\mathbf{E}}{v^3\\left(\\omega^2+\\frac{1}{\\tau\_{ei}^2}\\right)}\\frac{\\partial}{\\partial v}f\_0\\;.$$
Rearranging and taking the time averaged dot product with **E** yields:
$$\\langle\\mathbf{E}\\cdot\\mathbf{f}\_1\\rangle =\\frac{n\_iZ^2}{2v^3}\\frac{{E\_0}^2}{\\omega^2}\\frac{1}{\\left(1+\\frac{1}{\\omega^2\\tau\_{ei}^2}\\right)}\\frac{\\partial}{\\partial v}f\_0\\equiv \\frac{n\_iZ^2}{2v^3}\\frac{{E\_0}^2}{\\omega^2}g(\\omega\\tau\_{ei})\\frac{\\partial}{\\partial v}f\_0\\;,$$
where *E*<sub>0</sub> is the peak laser field. Assuming
*g*(*ω**τ*<sub>*e**i*</sub>) ≈ 1 (which is to say that the laser
frequency is much larger than the electron-ion collision frequency), we
get a contribution to **f**<sub>1</sub> that when contracted and time
averaged with **E** is both a source of heating in the *f*<sub>0</sub>
equation, and anisotropy in the $\\underline{\\underline{{f}}}\_2$
equation:
$$\\mathbf{f}\_{1{\\rm laser}} =\\left\[\\frac{\\mathbf{E}}{{E\_0}^2}\\right\] \\frac{1}{2}n\_iZ^2v\_0^2\\frac{1}{v^3}\\frac{\\partial}{\\partial v}f\_0
\\label{f1laser}$$
where *v*<sub>0</sub> = *E*<sub>0</sub>/*ω* is the maximum electron
oscillation velocity in the laser field. Inserting into the
*f*<sub>0</sub> equation yields Langdon’s heating operator:
$$\\frac{\\partial f\_0}{\\partial t} \\Bigg\|\_{IB}= \\frac{1}{6}n\_iZ^2v\_0^2\\frac{1}{v^2}\\frac{\\partial}{\\partial v}\\left(\\frac{1}{v}\\frac{\\partial}{\\partial v}f\_0\\right)\\;.$$
Likewise, inserting expression
<a href="#f1laser" data-reference-type="ref" data-reference="f1laser">[f1laser]</a>
into the reduced $\\underline{\\underline{{f}}}\_2$ equation:
$$\\begin{aligned}
\\frac{\\partial\\underline{\\underline{{{f}}}}\_2}{\\partial{t}}
         ={v}\\left(\\mathbf{{E}}\\,\\underline{\\underline{{\\mathbb{I}}}}-\\frac{1}{3}\\underline{\\underline{{\\mathbb{I}}}}\\,\\mathbf{{E}}\\right)
        \\cdot\\frac{\\partial }{\\partial {v}}\\left({\\mathbf{{f}}\_1/{v}}\\right)
         \\;,\\end{aligned}$$
yields an equivalent operator for electron distribution anisotropy:
$$\\frac{\\partial \\underline{\\underline{{f}}}\_2}{\\partial t}\\Bigg\|\_{IB} = \\frac{1}{2}n\_iZ^2v\_0^2 \\underline{\\underline{{P}}}\_Ev\\frac{\\partial}{\\partial v}\\left(\\frac{1}{v^4}\\frac{\\partial}{\\partial v}f\_0\\right)\\;,$$
where $\\underline{\\underline{{P}}}\_E$ is a tensor describing the
polarization state of the laser. For linear polarization, the tensor is
simply:
$$\\underline{\\underline{{P}}}\_E=\\mathbf{\\hat{e}}\\mathbf{\\hat{e}}-\\frac{1}{3}\\underline{\\underline{{\\mathbb{I}}}}\\;,$$
where **ê** is a unit vector in the polarization direction. The trace of
this is zero, which makes sense in terms of the anisotropic pressure
increasing in the polarization direction at the expense of the other two
mutually orthogonal directions. For circular polarization the tensor is
slightly more complicated:
$$\\underline{\\underline{{P}}}\_E=\\mathbf{\\hat{e}}\_1\\mathbf{\\hat{e}}\_1+2\\mathbf{\\hat{e}}\_1\\mathbf{\\hat{e}}\_2+\\mathbf{\\hat{e}}\_2\\mathbf{\\hat{e}}\_2-\\frac{1}{3}\\underline{\\underline{{\\mathbb{I}}}}\\;,$$
where **ê**<sub>1</sub> and **ê**<sub>2</sub> are the orthogonal unit
vectors describing the plane in which the laser is circularly polarized.
Note that we have used the symmetry property of the tensors,
**ê**<sub>1</sub>**ê**<sub>2</sub> = **ê**<sub>2</sub>**ê**<sub>1</sub>.
As it involves a second order derivative, it is worth explicitly showing
how the operator is finite differenced in <span
class="smallcaps">Impacta</span>:
$$\\frac{\\partial \\underline{\\underline{{f}}}\_2}{\\partial t}\\Bigg\|\_{IB}^{n+1,l+1} = \\frac{1}{2}n\_iZ^2v\_0^2 \\underline{\\underline{{P}}}\_E\\frac{v\_k}{\\Delta v\_k}\\frac{\\partial}{\\partial v}\\left(\\frac{1}{{v\_k}^4} F\_{i,j,k+1/2}\\right)\\;,$$
where
$$F\_{i,j,k+1/2}^{n+1}=\\frac{\\left({f\_0}\_{i,j,k+1}^{n+1}-{f\_0}\_{i,j,k}^{n+1}\\right)}{\\Delta v\_k}$$

## Gradient of *f*<sub>0</sub> in the *z* direction

A gradient in the *z* direction can be included by adding a gradient
term in the *f*<sub>1</sub> equation (see equation) due to either a
density gradient or temperature gradient. For density gradients,
*f*<sub>0</sub> ∝ *n*<sub>*e*</sub> so:
$$\\frac{\\partial f\_0}{\\partial z} = \\frac{1}{n\_e}\\frac{\\partial n\_e}{\\partial z}f\_0=\\frac{f\_0}{L\_n}
\\label{f1eqn:L\_n}$$
For simplicity, *L*<sub>*n*</sub> is a constant, which is the equivalent
of assuming *n*<sub>*e*</sub> is an exponential. Similarly an
*L*<sub>*T*</sub> an be defined for gradients in *T*<sub>*e*</sub>,
however assumptions must be made about the shape of the distribution
function in this case, which do not need to be made in the case of
density gradients.

In the *f*<sub>0</sub> equation, the is a gradient in *f*<sub>1*z*</sub>
that needs to be included in some form, as otherwise there is an
instability due to the
(*E*<sub>*z*</sub>/3*v*<sup>2</sup>)∂<sub>*v*</sub>(*v*<sup>2</sup>*f*<sub>1*z*</sub>)
term. This term gives a contribution:
$$\\left(\\frac{\\partial f\_0}{\\partial t}\\right)\_{Inst.} = \\frac{1}{3}E\_z\\frac{\\partial \\mathbf{f}\_1}{\\partial v}$$
The equation for **f**<sub>1</sub> can be expressed as:
$$\\begin{aligned}
    -\\;\\frac{{Z}^2{n}\_i}{{v}^3}\\:\\mathbf{{f}}\_1 ={v}{\\nabla}{f}\_0 -   
    \\mathbf{{E}}\\frac{\\partial {f}\_0}{\\partial {v}}
    \\;\\;.
    \\label{eqn:ETM\_f1} \\end{aligned}$$
neglecting $\\underline{\\underline{{f}}}\_2$ together with the magnetic
field and electron inertia terms. The time derivative of equation
<a href="#eqn:ETM_f1" data-reference-type="ref" data-reference="eqn:ETM_f1">[eqn:ETM_f1]</a>
for *f*<sub>1*z*</sub>, including the appropriate density gradient is
therefore:
$$\\begin{aligned}
    f\_{1z} =-\\frac{{v}^3}{{Z}^2{n}\_i}\\left({v}\\frac{1}{L\_n}\\frac{\\partial f\_0}{\\partial t} -    
    E\_Z\\frac{\\partial}{\\partial v}\\frac{\\partial f\_0}{\\partial t} \\right)
    \\;\\;.
    \\label{eqn:ETM\_f1} \\end{aligned}$$
From inserting equation
<a href="#f1eqn:L_n" data-reference-type="ref" data-reference="f1eqn:L_n">[f1eqn:L_n]</a>
into the first term in this equation yields a term:
$$\\left(\\frac{\\partial f\_{1z}}{\\partial t}\\right)\_{Inst.} = -\\frac{1}{3n\_iZ^2}\\frac{E\_z}{L\_n}v^4\\frac{\\partial f\_1}{\\partial v}$$
However, it can be shown that
*E*<sub>*z*</sub> ≃  − 1/2*T*<sub>*e*</sub>/*L*<sub>*n*</sub>, so this
term is:
$$\\left(\\frac{\\partial f\_{1z}}{\\partial t}\\right)\_{Inst.} = \\frac{1}{3n\_iZ^2}\\frac{E\_z}{L\_n^2}v^4\\frac{\\partial f\_1}{\\partial v}$$

