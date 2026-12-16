# Hydrodynamic Effects of Advanced Materials for Hypersonic Vehicles

This README summarises my MSc Advanced Aeronautics thesis, undertaken at Imperial College London between 2021 and 2022. 

Included is the source code used to generate results (originally written in Matlab, but since ported to Python), as well project aims, methodology, and selected results.

The scripts and source modules are organised as follows:

```text
scripts/
├── case_1.py                  Runs the streamwise heat-transfer case
├── material_sensitivity.py    Evaluates wall-material sensitivity
├── case_2_setup.py            Defines Case 2 settings and flow conditions
├── case_2_width_variance.py   Sweeps substrate tooth width
└── case_2_transient.py        Runs Case 2 transient analysis and animation
```

```text
src/
├── aero.py           Calculates aerodynamic and radiative heat transfer
├── flat_wall.py      Solves flat-wall heating and boundary heat flux
├── gas_dynamics.py   Calculates atmosphere and thermally perfect shock relations
├── materials.py      Supplies temperature-dependent Ti-6Al-4V properties
├── pde.py            Solves transient heat equations and interpolates results
├── substrate.py      Builds the Case 2 substrate geometry and thermal model
└── visualisation.py  Plots geometry and temperature fields and creates animations
```

# 1. Project Aims

The focus of this research project was to consider how turbulent transition
could be delayed in hypersonic boundary layers. Turbulence induced increased
aerodynamic heating and skin friction. The development of turbulence could be
offset by the introduction of a 100K temperature variation across the
spanwise axis of a hypersonic vehicle at intervals of 1-10mm.

This research project investigated the effect of thermal properties on the
ability of different materials to passively generate this 100K temperature
variation on the surface of a hypersonic vehicle, in response to heat transfer
from the boundary layer.

Conductivity was the most important material property. Materials exhibiting a
conductivity of 0.1 W/mK were the most versatile, with applications to the
widest variety of design conditions. Materials in the 1-10 W/mK range also
showed great promise when coupled with a higher-conductivity material.
Emissivity could also produce the desired variation, but was heavily
dependent on the flight conditions. For example, a 100K temperature
difference was produced with an oblique shock strength of 10 degrees at Mach
7.5 below 13km. Heat capacity and density had only a negligible impact on the
wall temperature.

The resulting material-selection conclusions were paired with other important
considerations, such as thermal expansion, service temperature and yield
strength. The objective was to show which material classes were relevant, and
how they interacted to produce optimal results.

The aims and objectives of the project were:

- Explored the mechanisms relevant to delaying transition to turbulence
- Identified the relevant thermophysical material properties by constructing a
  heat-transfer model
- Identified material combinations that satisfied these constraints
- Examined the limitations and viability of the approach

# 2. Methodology

To find the answers to the questions laid out in the summary of the literature
review, one must consider all thermodynamic aspects of the vehicle in flight.
One of the most crucial is aerodynamic heating produced by the interaction of
the vehicle with the hypersonic compressible boundary layer. This is a
fundamental design consideration for hypersonic vehicles.

## Geometry

The illustrated 2D geometry consists of two components: a wedge acting as a
shock generator, followed by a plate. This geometry forms the foundation of
The heat-transfer models described below. Each component is selected for its
simplicity. Analytical relations for oblique-shock growth around a wedge and
wall heating on a flat plate are well understood and documented.

<p align="center"><img src="data/Final_Methodology_Plot.png" alt="2D wedge and plate geometry" width="420"></p>
<p align="center"><em>2D wedge and plate geometry</em></p>

The plate consists of two materials meeting at a boundary: the wall material
and an internal material representing the overall material properties of a
hypersonic vehicle.

An oblique shock is used to allow variation in the post-shock boundary-layer
conditions. Oblique shocks are also much simpler to model than bow shocks.

## Mathematical modelling and expressions

The overarching assumptions are that the flow is laminar and has a low
Reynolds number. This assumption is made because of the low density and
viscosity of the upper atmosphere, where re-entry vehicles fly.

### Aerodynamic heating

The fundamental theories governing aerodynamic heating over a flat plate are
summarised by Van Driest in 1956
`[vandriest_heating_flatplate]`. The following expression relates heating to
density ($\rho$), velocity ($V$), heat capacity ($C_p$), Stanton number
($St$), adiabatic wall temperature ($T_{aw}$), and wall temperature ($T_w$):

$$
\dot{q}_{\text{aero}} = \rho V C_p St (T_{aw} - T_w)
$$

The adiabatic wall temperature is the wall temperature at which heat transfer
to the wall is zero; the wall is considered insulated
`[anderson2000hypersonic, vandriest_heating_flatplate]`. It is related to the
recovery factor of the boundary layer. Hypersonic flows have a high proportion
of kinetic energy relative to internal energy, as kinetic energy scales with
the square of velocity. The proportion of kinetic energy converted to internal
energy from the edge of the boundary layer to the wall is called the recovery
factor ($r$) `[anderson2000hypersonic]`:

$$
r = \frac{h_{aw} - h_e}{h_0 - h_e}
$$

$$
T_{aw} = T_e + \frac{\frac{1}{2} r u_e^2}{C_p}
$$

Here, $h$ is enthalpy. The subscripts $aw$, $e$, and $0$ denote the adiabatic
wall, boundary-layer edge, and stagnation conditions, respectively. For
laminar flows, the recovery factor can be approximated as the square root of
the Prandtl number, $r = \sqrt{Pr}$. The Prandtl number is a dimensionless
quantity relating the thicknesses of the thermal and viscous boundary layers:

$$
Pr = \frac{C_p \mu}{k}
$$

The Stanton number ($St$), the ratio of the heat-transfer coefficient to the
heat capacity of a fluid, is defined using the Chilton-Colburn analogy:

$$
St = \frac{c_f}{2} Pr^{-2/3}
$$

The Chilton-Colburn analogy is used in place of Reynolds' analogy because the
Prandtl number is not assumed to be unity.

This expression applies to flow over a flat plate with a zero streamwise
pressure gradient. Therefore, the skin-friction coefficient is approximated
using the Blasius boundary-layer expression:

$$
c_f = \frac{0.664}{\sqrt{Re_x}}
$$

where $Re_x$ is the Reynolds number:

$$
Re_x = \frac{\rho V L}{\mu}
$$

Thermodynamic properties of air in the hypersonic boundary layer are estimated
using a reference temperature developed by Eckert. This accounts for the
considerable temperature variation within the hypersonic boundary layer
`[anderson2000hypersonic]`:

$$
\frac{T^*_{\text{lam}}}{T_e}
= 0.45 + 0.55 \frac{T_{\text{wall}}}{T_e} +
0.16r (\frac{\gamma - 1}{2}) M_e^2
$$

Radiative heat transfer becomes increasingly dominant at high temperatures,
as it scales with the fourth power of temperature, and is therefore included.
The Stefan-Boltzmann equation is used to compute heat transfer. $T_{\text{back}}$
is the temperature of the surroundings into which energy is transferred; it is
assumed to be the freestream temperature ($T_1$):

$$
\dot{q}_{\text{emissive}}
= \epsilon \sigma (T_{\text{wall}}^4 - T_{\text{back}}^4)
$$

Here, $\epsilon$ is the surface emissivity and $\sigma$ is the
Stefan-Boltzmann constant, $5.67 \times 10^{-8}$.

#### Limitations

Real hypersonic boundary layers are also affected by entropy layers and
pressure variations induced by weak and strong flow interactions
`[anderson2000hypersonic]`. They are compressible and have streamwise pressure
gradients. These effects are omitted here to reduce the complexity of the
heating calculations.

### Effect of altitude on freestream conditions

To model how flight conditions affect heating, temperature and pressure are
computed using the following expressions for Earth's atmosphere at different
altitudes `[earth_atmosphere_model_nasa]`:

<table align="center">
<thead>
<tr><th>Variable</th><th><i>h</i> &lt; 11,000</th><th>11,000 &lt; <i>h</i> &lt; 25,000</th><th><i>h</i> &gt; 25,000</th></tr>
</thead>
<tbody>
<tr><td><i>T</i> (°C)</td><td><i>T</i> = 15.04 - 0.00649<i>h</i></td><td><i>T</i> = -56.46</td><td><i>T</i> = -131.21 + 0.0299<i>h</i></td></tr>
<tr><td><i>P</i> (Pa)</td><td><i>P</i> = 101.19 [(<i>T</i> + 273.15) / 288.08]<sup>5.256</sup></td><td><i>P</i> = 22.65e<sup>(1.73 - 0.000157<i>h</i>)</sup></td><td><i>P</i> = 2.488 [(<i>T</i> + 273.15) / 288.08]<sup>-11.388</sup></td></tr>
</tbody>
</table>

### Calorically imperfect, thermally perfect gas effects

At increased temperatures, gas properties vary due to vibration effects, among
others. These changes can be modelled using expressions for a thermally
perfect gas (TPG).

NASA's NACA Report 1135 from the 1950s `[naca1135]` describes the derivation
of these expressions. Specific heat capacities at constant volume and
pressure, and the specific heat ratio, are reproduced below:

$$
C_v(T) = (C_v)_{\text{perf}}
\{1 + (\gamma_{\text{perf}} - 1)
[(\frac{\theta}{T})^2
\frac{e^{\theta/T}}{(e^{\theta/T} - 1)^2}]\}
$$

$$
C_p(T) = (C_p)_{\text{perf}}
\{1 + \frac{\gamma_{\text{perf}} - 1}{\gamma_{\text{perf}}}
[(\frac{\theta}{T})^2
\frac{e^{\theta/T}}{(e^{\theta/T} - 1)^2}]\}
$$

$$
\gamma(T) = 1 +
\frac{\gamma_{\text{perf}} - 1}
{1 + (\gamma_{\text{perf}} - 1)
[(\frac{\theta}{T})^2
\frac{e^{\theta/T}}{(e^{\theta/T} - 1)^2}]}
$$

Sutherland's law expressions for air conductivity and viscosity are used
`[white2006viscous]` to model their temperature dependence. In
both expressions, $T_0$ is 273 K:

$$
k(T) = k_0 (\frac{T_0}{T})^{3/2}
\frac{T_0 + S_k}{T + S_k}
$$

Here, $k_0 = 0.0241$ and the source text gives $S_\mu = 194$ K.

$$
\mu(T) = \mu_0 (\frac{T_0}{T})^{3/2}
\frac{T_0 + S_\mu}{T + S_\mu}
$$

Here, $\mu_0 = 1.716 \times 10^{-5}\ \mathrm{N\,s/m^2}$ and
$S_\mu = 111$ K.

### Oblique-shock behaviour

The TPG behaviour described above is also used to calculate post-shock flight
conditions. NACA Report 1135 `[naca1135]` details the following expressions
and their derivations:

$$
M_2^2 =
\frac{2T_1}{\gamma_2 T_2}
[
\frac{\gamma_1 M_1^2}{2} +
\frac{\gamma_{\mathrm{perf}}}{\gamma_{\mathrm{perf}} - 1}
(1 - \frac{T_2}{T_1}) +
\frac{\theta}{T_1}
(
\frac{1}{e^{\theta/T_1} - 1} -
\frac{1}{e^{\theta/T_2} - 1}
)
]
$$

$$
\frac{P_1}{P_2}
= \frac{1}{2}
\{
(1 + \gamma_2 M_2^2) -
\frac{T_1}{T_2}(1 + \gamma_1 M_1^2) +
\sqrt{
[
(1 + \gamma_2 M_2^2) -
\frac{T_1}{T_2}(1 + \gamma_1 M_1^2)
]^2 +
4\frac{T_1}{T_2}
}
\}
$$

$$
\sin^2(\theta) =
\frac{(\frac{\gamma_2}{\gamma_1})
(\frac{T_2}{T_1})
(\frac{M_2}{M_1}) - 1}
{(\frac{\rho_2}{\rho_1}) - 1}
$$

$$
\cot(\delta) = \tan(\theta)
(\frac{\gamma_1 M_1^2}{\frac{P_2}{P_1}} - 1)
$$

### Numerical methods

#### Oblique shock

The oblique relations are solved by selecting a value of $T_1/T_2$, then
using it to calculate the post-shock Mach number, pressure ratio, shock angle,
and wedge angle. The results are stored in a matrix. Post-shock conditions for
the selected flight conditions are interpolated from this matrix. A small
step size is used when varying the temperature ratio to capture the oblique
shock behaviour accurately during interpolation.

#### Reference temperature and gas properties

The reference-temperature expression (Equation 5) depends on gas properties
(specific heat and Prandtl number), which themselves depend on the reference
temperature. This coupled system is solved using bisection (also known as
binary search or interval halving). In practice, five iterations of five to
ten bisections each are required to converge on an accurate value.

### Thermophysical properties of the interior

The hypersonic vehicle is modelled as a thermal reservoir (a block of solid
titanium) attached to the wall. The alloy representing the vehicle is
Ti-6Al-4V, which is widely used in aerospace.

Thermal characteristics of the reservoir must be represented to calculate the
vehicle's temperature accurately. Metals such as titanium exhibit variations
in specific heat capacity, conductivity, and density as temperature changes.
The model accounts for variations in specific heat capacity and conductivity.
Density is assumed constant because the vehicle geometry does not change with
time. Thermophysical data is sourced from available literature.

<p align="center">
  <img src="data/ti_thermalconductivity.PNG" alt="Ti-6Al-4V conductivity" width="340">
  <img src="data/ti_specificheat.PNG" alt="Ti-6Al-4V specific heat capacity" width="340">
</p>
<p align="center"><em>Ti-6Al-4V conductivity and specific heat capacity. The spikes indicate the alloy's phase change from alpha to beta.</em></p>

## PDEs, initial and boundary conditions, and meshing

The original analysis code uses MATLAB's Partial Differential Equations
Toolbox `[MATLAB_toolbox_Link]`. The Python implementation uses scikit-fem to
solve the transient heat equation.

### Initial and boundary conditions

At $t = 0$ s, the entire structure has a uniform temperature of 300 K. All
edges other than the upper surface, which is in contact with the atmosphere,
are perfectly insulated. The boundary conditions are based on
`[boundary_conditions, thermal_BCs]`.

<p align="center"><img src="data/boundary_condition_diagram_white_background.png" alt="Thermal model geometry with boundary conditions" width="420"></p>
<p align="center"><em>Thermal model geometry with boundary conditions</em></p>

Boundary 1 represents the energy balance between conduction into the
structure and aerodynamic heating/emission from the surface:

$$
-k \frac{dT(x,y_w,t)}{dy}
= h[T_w(x,y_w,t) - T_{aw}(x,y_w,t)] -
\epsilon\sigma[T_w(x,y_w,t)^4 - T_2^4]
$$

Boundary 2 represents the interface between the two materials. Their
temperatures and heat transfer at the interface (at height $y_b$) are
continuous:

$$
T_1(x,y_b,t) = T_2(x,y_b,t)
$$

$$
-k_1 \frac{dT(x,y_b,t)}{dy}
= -k_2 \frac{dT(x,y_b,t)}{dy}
$$

Boundaries 3–5 are insulated and represented by a zero-flux Neumann condition:

$$
\frac{\partial T}{\partial n}(x,y,t) = 0
$$

The subscripts $w$ and $b$ denote the wall and boundary, respectively.

### PDEs describing the system

Heat transfer is expressed as two partial differential equations (PDEs), one
for the wall and one for the interior. $Q_{\text{boundary}}$ represents the
energy flowing from the wall into the interior across their shared boundary
`[MATLAB_HEat_transfer_page_Link]`:

$$
\rho_w C_{p,w}\frac{\partial T}{\partial t} -
\nabla \cdot (k_w \nabla T)
= Q_{\text{aero}} - Q_{\text{rad}} - Q_b
$$

$$
\rho_i C_{p,i}\frac{\partial T}{\partial t} -
\nabla \cdot (k_i \nabla T)
= Q_b
$$

$Q_{\text{rad}}$ is the energy radiated from the structure, and
$Q_{\text{aero}}$ is the energy transferred into it by the atmosphere.

### Mesh

A triangular mesh is used. Mesh sizing is selected following a mesh
independence study.

<p align="center"><img src="data/2D_HFM_Mesh.png" alt="Example triangular mesh" width="420"></p>
<p align="center"><em>Example triangular mesh</em></p>

### Transience

Transience is important because hypersonic vehicles have different flight
durations. For example, the flight duration of a re-entry vehicle differs
substantially from that of a hypersonic transatlantic aircraft. As time
progresses, heat transfer throughout the vehicle and at its surface changes
with wall temperature. This affects the potential to generate a variable wall
temperature difference.

Calculations are evaluated at flight times of 100, 1,000, and 10,000 s
(1 minute 40 seconds, 16 minutes 40 seconds, and 2 hours 46 minutes
40 seconds).

# 4. Selected Results and Discussion

### Validation and convergence

Comparisons with experimental and numerical data from Mallinson et al show
only minor deviations. These are most likely due to limited analysis of the
pressure rises in the boundary layer. Various other components of the code,
including the shock behaviour and thermally perfect gas effects, are also
validated. They show little to no deviation (which is expected as they are
well-established analytical methods).

Convergence studies are performed to ensure that sufficiently accurate
solving parameters are employed. There is a trade off between the accuracy of
a result and the time investment made into calculating that result. An
analysis such as this one shows that there is little gain to be made when
reducing the mesh element size below 0.05 or the time step below 1 second.
However, these are general observations. For example, calculations which
involve extremely small flight times (in the order of magnitude of 10 or 100
seconds) use smaller time steps. Likewise, finer meshes are used for
geometries with smaller features (in the order of magnitude of 1mm or smaller).

<p align="center"><img src="data/Mesh_Independence_white_background.png" alt="Mesh independence study" width="420"></p>
<p align="center"><em>Mesh independence study</em></p>

<p align="center"><img src="data/Time_Step_Independence_white_background.png" alt="Time-step independence study" width="420"></p>
<p align="center"><em>Time-step independence study</em></p>

### Case 1: Streamwise

#### Methods

Surface temperature distributions are calculated for a variety of wall
materials, with the internal material remaining Ti-6Al-4V. A reference point
at the plate's leading edge is selected to compare materials while keeping
other variables constant.

<p align="center"><img src="data/2D_streamwise_point_marked_white_background.png" alt="Streamwise case with reference point marked" width="420"></p>
<p align="center"><em>Streamwise case with reference point marked</em></p>

Control parameters:

<table align="center">
<thead>
<tr><th>Category</th><th>Parameter</th><th>Value</th></tr>
</thead>
<tbody>
<tr><td>Atmospheric conditions</td><td>Mach number</td><td>5</td></tr>
<tr><td>Atmospheric conditions</td><td>Altitude</td><td>20,000 m</td></tr>
<tr><td>Atmospheric conditions</td><td>Wedge angle</td><td>10°</td></tr>
<tr><td>Dimensions</td><td>L<sub>plate</sub></td><td>0.8 m</td></tr>
<tr><td>Dimensions</td><td>W<sub>wall</sub></td><td>0.05 m</td></tr>
<tr><td>Dimensions</td><td>w<sub>interior</sub></td><td>0.2 m</td></tr>
<tr><td>Wall material</td><td>k<sub>wall</sub></td><td>50 W m<sup>−1</sup> K<sup>−1</sup></td></tr>
<tr><td>Wall material</td><td>C<sub>p,wall</sub></td><td>500 J kg<sup>−1</sup> K<sup>−1</sup></td></tr>
<tr><td>Wall material</td><td>ρ<sub>wall</sub></td><td>5,000 kg m<sup>−3</sup></td></tr>
<tr><td>Wall material</td><td>ε<sub>surface</sub></td><td>0.5</td></tr>
</tbody>
</table>

#### Results

The contrasting time-dependent behaviour of the wall and average reservoir
temperatures is clear. The two behave as expected, with the reservoir
initially increasing in temperature much more slowly than the wall. The wall
heat flux is also shown, and it reduces as wall temperature increases.

<p align="center"><img src="data/baseline_transcience_different_times.png" alt="Transient temperature contours" width="420"></p>
<p align="center"><em>Transient temperature contours</em></p>

Of all material properties, conductivity shows the highest
effect on wall temperature. The key range of conductivity is between 0.1 and
100 W/mK, with the largest gradients occurring in the 1-10 W/mK range. This
critical range appears unaffected by flight length, heat capacity, density or
wall thickness.

<p align="center"><img src="data/k_Variance_Time_white_background.png" alt="Conductivity variation over time" width="420"></p>
<p align="center"><em>Conductivity variation over time</em></p>

Emissivity variations at baseline conditions are very limited. Significant
temperature variations are only apparent at 10,000s of flight. Nevertheless,
varying surface emissivity to produce a temperature differential remains
useful depending on the flight conditions. As the temperature variation
induced by emissivity variations depends strongly on wall flux, variable
emissive surfaces are more appropriate for flight conditions experiencing
high levels of heating (such as a high Mach number or low altitude).

Unlike emissivity and conductivity, heat capacity and density do not show
much potential. Heat capacity takes time to ramp up to the point where it
becomes a useful tool over longer-duration flights.

### Case 2: Spanwise

#### Methods

Spanwise analysis extends the geometry into the $z$ axis. The geometry is
similar to the initial one shown in the 2D geometry figure. The aim is to
understand the effect of spanwise spacing; a range of 1–10 mm is considered.

<p align="center"><img src="data/3D_Geometry_white_background.png" alt="3D spanwise geometry" width="420"></p>
<p align="center"><em>3D spanwise geometry</em></p>

A full 3D analysis is not necessary to assess the ability to generate a 100 K
temperature variation. Instead, 2D spanwise geometries are generated by taking
a cut through the 3D geometry. Two analyses are conducted: one with three
materials (two alternating wall materials and the interior), and one with two
materials (one wall material with alternating wall depth).

##### Design case 1: Interchanging surface material

The spanwise material spacing is denoted by
$W_{\mathrm{spanwise\,material\,spacing}}$.

<p align="center"><img src="data/2D_spanwise_case_1_white_background.png" alt="Interchanging surface model for design case 1" width="420"></p>
<p align="center"><em>Interchanging surface model for design case 1</em></p>

##### Design case 2: Substrate and wall model

This model consists of two interlocked materials in a jigsaw-like pattern. The
lower material is the substrate and the upper material is the wall. They
interlock through a series of teeth. The spanwise spacing is denoted by
$L_{\text{tooth}}$.

<p align="center"><img src="data/2D_spanwise_case_2_white_background.png" alt="Substrate model for design case 2" width="420"></p>
<p align="center"><em>Substrate model for design case 2</em></p>

Because many variables affect this case, an optimisation process is used to
identify those with the greatest effect on temperature variation. A more
complicated machine-learning hyperparameter approach is not selected because
of time constraints. Spanwise spacing is held constant at 1 mm.

Code generates and meshes the geometry from the specified dimensions.

<p align="center"><img src="data/optimisation_flowchart_white_background.png" alt="Optimisation flowchart for substrate-model parameters" width="420"></p>
<p align="center"><em>Optimisation flowchart for substrate-model parameters</em></p>

Bounds are selected based on relevant material properties and manufacturing
constraints:

<table align="center">
<thead>
<tr><th>Category</th><th>Parameter</th><th>Range</th></tr>
</thead>
<tbody>
<tr><td>Substrate dimensions</td><td>W<sub>tooth</sub></td><td>1–10 mm</td></tr>
<tr><td>Substrate dimensions</td><td>W<sub>wall</sub></td><td>1–10 mm</td></tr>
<tr><td>Substrate dimensions</td><td>W<sub>substrate</sub></td><td>1–10 mm</td></tr>
<tr><td>Substrate properties</td><td>k<sub>wall</sub></td><td>0.1–500 W m<sup>−1</sup> K<sup>−1</sup></td></tr>
<tr><td>Substrate properties</td><td>C<sub>p,wall</sub></td><td>100–1,000 J kg<sup>−1</sup> K<sup>−1</sup></td></tr>
<tr><td>Substrate properties</td><td>ε<sub>surface</sub></td><td>0–1</td></tr>
<tr><td>Substrate properties</td><td>k<sub>interior</sub></td><td>0.1–500 W m<sup>−1</sup> K<sup>−1</sup></td></tr>
<tr><td>Substrate properties</td><td>C<sub>p,interior</sub></td><td>100–1,000 J kg<sup>−1</sup> K<sup>−1</sup></td></tr>
</tbody>
</table>

#### Results

Conductivity variation is found to produce extremely large variations, far
above the 100 K required. On the other hand, heat-capacity variation produces
a temperature difference two orders of magnitude lower.

<p align="center"><img src="data/spanwise_conductivity_analysis_white_background.png" alt="Spanwise conductivity analysis" width="420"></p>
<p align="center"><em>Spanwise conductivity analysis</em></p>

<p align="center"><img src="data/spanwise_heatcapacity_analysis_white_background.png" alt="Spanwise heat-capacity analysis" width="420"></p>
<p align="center"><em>Spanwise heat-capacity analysis</em></p>

The temperature contours illustrate the behaviour of the internal temperature
field (all results are for an elapsed time of 1000s).

<p align="center"><img src="data/1cm_substrate_contour.png" alt="Substrate-model temperature contours" width="420"></p>
<p align="center"><em>Variance of wall temperature at 0.2m with wall thickness at different stages of flight, with the colour bar units being in Kelvin</em></p>

The Case 2 transient run also produces an animation of the temperature field
over the full 10,000-second simulation.

<p align="center"><img src="data/case2_temperature.gif" alt="Case 2 transient temperature field animation" width="460"></p>
<p align="center"><em>Case 2 transient temperature field throughout the simulation</em></p>

<p align="center"><img src="data/spanwise_dT_v_notch_width_white_background.png" alt="Substrate-model temperature variation against notch width" width="420"></p>
<p align="center"><em>Substrate-model temperature variation against notch width</em></p>

<p align="center"><img src="data/spanwise_dT_v_time_white_background.png" alt="Substrate-model temperature variation over time" width="420"></p>
<p align="center"><em>Substrate-model temperature variation over time</em></p>

The primary conclusion from these figures is that thicker notch spacing
produces a larger temperature variation. The minimum viable geometry here
appears to be 4mm. The temperature variation peaks before 1000s, then
decreases. It rises rapidly at the beginning of flight, with 100s being
achieved very shortly after the beginning of flight. The geometry for these
calculations is optimised for a 1cm notch spacing.

The dominant material property for generating a wall temperature differential
is conductivity. Emissivity is also useful, with the caveat that it is
applicable only under specific flight conditions.

# 5. References
The following references are cited in the methodology and results chapters.
Their source records are in [`diss/_bibliography.bib`](diss/_bibliography.bib).

- **ANSYS Granta EduPack** (`CES_Granta_Edupack`).
  [Product information](https://www.ansys.com/en-gb/products/materials/granta-edupack)
- **Jafari, D., Wits, W. W., Vaneker, T. H. J., Demir, A. G., Previtali, B.,
  Geurts, B. J. and Gibson, I.** (2020). “Pulsed mode selective laser melting
  of porous structures: Structural and thermophysical characterization.”
  *Additive Manufacturing*, 35, 101263.
  [doi:10.1016/j.addma.2020.101263](https://doi.org/10.1016/j.addma.2020.101263)
  (`JAFARI2020101263`)
- **Daryabeigi, K., Cunnington, G. R. and Knutson, J. R.** (2013). “Heat
  transfer modeling for rigid high-temperature fibrous insulation.” *Journal
  of Thermophysics and Heat Transfer*, 27(3), 414–421. (`aetb`)
- **Substech** (`al_li_properties`). “Wrought Aluminium Lithium Alloy 8090.”
  [Material information](https://www.substech.com/dokuwiki/doku.php?id=wrought_aluminum-lithium_alloy_8090)
- **Daryabeigi, K.** (2003). “Heat transfer in high-temperature fibrous
  insulation.” *Journal of Thermophysics and Heat Transfer*, 17(1), 10–20.
  (`alumina_fibre`)
- **Anderson, J. D.** (2000). *Hypersonic and High Temperature Gas Dynamics*.
  AIAA. (`anderson2000hypersonic`)
- **Bhat, B. N.** (2018). “Chapter 2, Aerospace materials and applications.”
  In *Aerospace Materials and Applications*. AIAA. (`bhat2018aerospace`)
- **Nuclear Power** (`boundary_conditions`). “Boundary and Initial
  Conditions.”
  [Article](https://www.nuclear-power.com/nuclear-engineering/heat-transfer/thermal-conduction/heat-conduction-equation/boundary-and-initial-conditions/)
- **Mohanty, A. and Srivastava, V.** (2012). “Compressive failure analysis of
  alumina nanoparticles dispersed short glass/carbon fiber reinforced epoxy
  hybrid composites.” *International Journal of Scientific & Engineering
  Research*. (`density_of_metals_aerospace`)
- **Wanhill, R.** (2018). “Physical Property Significances for Aerospace
  Structural Materials.” (`density_of_metals_composites`)
- **NASA** (`earth_atmosphere_model_nasa`). “Earth Atmosphere Model.”
  [Atmosphere model](https://www.grc.nasa.gov/www/k-12/airplane/atmosmet.html)
- **NASA** (2006). “Orbiter thermal protection system.” *FS-2004-09-014-KSC
  (Rev. 2006)*. (`facts2006orbiter`)
- **Furlan, K. P., Larsson, E., Diaz, A., Holler, M., Krekeler, T., Ritter,
  M., Petrov, A. Yu., Eich, M., Blick, R., Schneider, G. A., Greving, I.,
  Zierold, R. and Janßen, R.** (2018). “Photonic materials for high-temperature
  applications: Synthesis and characterization by X-ray ptychographic
  tomography.” *Applied Materials Today*, 13, 359–369.
  (`high_temperature_phononic_materials`)
- **Mallinson, S. G. and Milthorpe, J. F.** (1995). “An Experimental and
  Numerical Study of Hypersonic Flat Plate Flow.” *Twelfth Australasian Fluid
  Mechanics Conference*, 803–806. (`mallinson`)
- **Uday, M. B., Ahmad-Fauzi, M. N., Noor, A. M. and Rajoo, S.** (2016).
  “Current Issues and Problems in the Joining of Ceramic to Metal.” In
  *Joining Technologies*. InTech. [doi:10.5772/64524](https://doi.org/10.5772/64524)
  (`metals_ceramcs_thermal_expansion`)
- **AMES Staff** (1953). *NACA Report 1135: Equations, Tables and Charts for
  Compressible Flow*. National Advisory Committee for Aeronautics.
  (`naca1135`)
- **Ravindra, N., Abedrabbo, S., Chen, W., Tong, F., Nanda, A. and Speranza,
  A.** (1998). “Temperature-dependent emissivity of silicon-related materials
  and structures.” *IEEE Transactions on Semiconductor Manufacturing*, 11,
  30–39. [doi:10.1109/66.661282](https://doi.org/10.1109/66.661282)
  (`oxide_thickness`)
- **Nomura, M., Anufriev, R., Zhang, Z., Maire, J., Guo, Y., Yanagisawa, R.
  and Volz, S.** (2022). “Review of thermal transport in phononic crystals.”
  *Materials Today Physics*, 100613. (`phononic`)
- **Fiedler, T., Pesetskaya, E., Ochsner, A. and Grácio, J.** (2006).
  “Calculations of the thermal conductivity of porous materials.” *Materials
  Science Forum*, 514, 754–758. (`porosity_equations`)
- **Carvalho, P. H. S. and de Lemos, M. J. S.** (2019). “Role of porosity and
  solid-to-fluid thermal conductivity ratio on turbulent combined heat and
  mass transfer in a porous cavity.” *International Journal of Heat and Mass
  Transfer*, 132, 221–237.
  [doi:10.1016/j.ijheatmasstransfer.2018.11.137](https://doi.org/10.1016/j.ijheatmasstransfer.2018.11.137)
  (`porous_bl_interaction`)
- **Radu, V., Paffumi, E., Taylor, N. and Nilsson, K.-F.** (2009). “A study
  on fatigue crack growth in the high cycle domain assuming sinusoidal thermal
  loading.” *International Journal of Pressure Vessels and Piping*, 86(12),
  818–829. (`radu2009study`)
- **Jin, Z.-H. and Batra, R. C.** (1996). “Stress Intensity Relaxation at the
  Tip of an Edge Crack in a Functionally Graded Materials Subjected to a
  Thermal Shock.” *Journal of Thermal Stresses*, 19, 317–339.
  [doi:10.1080/01495739608946178](https://doi.org/10.1080/01495739608946178)
  (`skin_stress`)
- **Pentenrieder, B.** (2005). “Finite element solutions of heat conduction
  problems in complicated 3D geometries using the multigrid method.”
  Technische Universität München. (`thermal_BCs`)
- **Milošević, N. and Aleksić, I.** (2012). “Thermophysical properties of
  solid phase Ti-6Al-4V alloy over a wide temperature range.” *International
  Journal of Materials Research*, 103(6), 707–714. (`ti_properties`)
- **Substech** (`ti_young_modulus`). “Properties: Titanium Ti6Al4V Grade 5.”
  [Material information](https://www.azom.com/properties.aspx?ArticleID=1547)
- **Van Driest, E. R.** (1956). *The Problem of Aerodynamic Heating*.
  Institute of the Aeronautical Sciences. (`vandriest_heating_flatplate`)
- **White, F. M.** (2006). *Viscous Fluid Flow*. McGraw-Hill. (`white2006viscous`)
- **Yuen, W., Cunningham, G. and Takara, E.** (2003). “Combined
  Conductive/Radiative Heat Transfer in High Porosity Fibrous Insulation
  Materials: Theory and Experiment.” (`yuen_combined_2003`)
