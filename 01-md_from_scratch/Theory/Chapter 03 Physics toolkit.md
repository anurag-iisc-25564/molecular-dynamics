> All the corresponding python implementation are present in ***02_physics_toolkit.ipynb*** in the code section

### Lennard-Jones potential in three dimensions

- Consider two atoms placed anywhere in space and let their positions be :

$$
\vec{r_i} = (x_i,y_i,z_i)
$$
$$
\vec{r_j} = (x_j,y_j,z_j)
$$

- We define their relative positions and distance between as :

$$
\vec{r_{ij}} = \vec{r_i} - \vec{r_j}
$$
$$
r_{ij} = |\vec{r_{ij}}|
$$

- Hence the magnitude of Lennard-Jones force is given by :


$$
F(r_{ij}) = \frac{24 \epsilon}{r_{ij}} \begin{bmatrix} 2 (\frac{\sigma}{r_{ij}})^{12} - (\frac{\sigma}{r_{ij}})^6 \end{bmatrix}
$$

and the corresponding direction is given by :

$$
\hat{\vec{r_{ij}}} = \frac{\vec{r_{ij}}}{r_{ij}}
$$

- Therefore, the force vector becomes :


$$
\vec{F_{ij}} = F(r_{ij})   \frac{\vec{r_{ij}}}{r_{ij}}
$$

- Substituting the scalar force 

$$
\vec{F_{ij}}  = \frac{24 \epsilon}{r_{ij}^2} \begin{bmatrix} 2 (\frac{\sigma}{r_{ij}})^{12} - (\frac{\sigma}{r_{ij}})^6 \end{bmatrix}  \vec{r_{ij}}
$$

### Cut-off distance

- Since Lennard-Jones interaction becomes very weak at large distances, we introduce a cut-off radius $r_c$ , beyond which we neglect the interaction.

![](../../attachments/Pasted%20image%2020261211123714.png)

- For Lennard-Jones we use :

$$
r_c = 2.5 \sigma
$$

At this separation ,

$$
U(r_c) = - 0.01632  \epsilon
$$

- This shows that at $r = r_c$ , only 1.63 % of the wall depth remains
- Therefore we introduce a ***Truncated potential*** 

$$
U_{\text{trunc}}(r) =
\begin{cases}
U(r), & r \lt r_c \\
0, & r \geq r_c
\end{cases}
$$

But we need to eliminate the discontinuity at the boundary $r = r_c$ , thus we define ***shifted potential***.

$$
\boxed{
U_{\text{shift}}(r) =
\begin{cases}
U(r) - U(r_c), & r \lt r_c \\
0, & r \geq r_c
\end{cases}
}
$$

> ***Tail corrections*** : Even though individual interactions beyond the cut-off are weak, there can be many such atoms. Tail corrections approximately account for these neglected long-range interactions in suitable homogeneous systems.


### Real and reduced units

- For Lennard-Jones simulation, we can simplify the equation by using ***reduced units***. 
- Express distance in multiples of $\sigma$ :

$$
r^{*} = \frac{r}{\sigma}
$$

- Express energy in multiples of $\epsilon$ :

$$
U^* = \frac{U}{\epsilon}
$$

- Express mass in multiples of a reference atomic mass $m_0$ :

$$
m^* = \frac{m}{m_0}
$$

- This reduces Lennard-Jones potential to the following :


$$
U^{\ast}(r^{\ast}) = 4\left[(r^{\ast})^{-12} - (r^{\ast})^{-6}\right]
$$

- Hence in this system we have :

$$
\boxed{\sigma^{\ast} = \epsilon^{\ast} = m_0^{\ast} = k_B^{\ast} = 1}
$$


> **Complete reduced-unit table**

| Quantity       | Characteristic unit | Reduced quantity     |
| -------------- | ------------------- | -------------------- |
| Length         | $\sigma$            | $r/\sigma$           |
| Energy         | $\epsilon$          | $U/\epsilon$         |
| Mass           | $m_0$               | $m/m_0$              |
| Temperature    | $\epsilon/k_B$      | $k_BT/\epsilon$      |
| Time           | $\tau$              | $t/\tau$             |
| Velocity       | $\sigma/\tau$       | $v\tau/\sigma$       |
| Force          | $\epsilon/\sigma$   | $F\sigma/\epsilon$   |
| Pressure       | $\epsilon/\sigma^3$ | $P\sigma^3/\epsilon$ |
| Number density | $1/\sigma^3$        | $N\sigma^3$          |

### Temperature and kinetic energy

- ***Equipartition theorem*** : "Every independent quadratic kinetic degree of freedom contributes an average energy of $\frac{1}{2} k_{B}T$ "

For an atom moving in three dimensions ,

$$
K = \frac{1}{2} m v_x^2 + \frac{1}{2} m v_y^2 + \frac{1}{2} m v_z^2
$$

therefore, 

$$
<K> = \frac{3}{2} k_{B} T
$$

and hence, for for a system with $N_f$ degrees of freedoms we have , 

$$
<K_{\text{total}}> = \frac{N_f}{2} k_BT
$$

- Hence we define the instantaneous kinetic temperature as 


$$
 \boxed{T=\frac{2K_{\text{total}}}{N_fk_B}} 
$$

where

$$
K_{\text{total}}=\sum_{i=1}^{N}\frac12 m_iv_i^2 
$$
> Sometimes we remove the center-of-mass motion hence this reduces the degrees of freedom to 3 N - 3


### Maxwell-Boltzmann distribution

- At thermal equilibrium, each velocity component follows a normal distribution: 

$$
v_x,v_y,v_z\sim \mathcal N \left(0,\frac{k_BT}{m}\right) 
$$

- for a normal random variable :

$$
f(x)=\frac{1}{\sqrt{2\pi s^2}} e^{-\frac{(x-\mu)^2}{2s^2}}
$$

therefore, for this velocity we have the distribution :

$$
\boxed{ f_{v_x}(v_x)= \sqrt{\frac{m}{2\pi k_BT}} e^{-\frac{mv_x^2}{2k_BT}} } 
$$

thus, the joint probability density becomes

$$
f(v_x,v_y,v_z)= \left(\frac{m}{2\pi k_BT}\right)^{3/2} e^{-\frac{m(v_x^2+v_y^2+v_z^2)}{2k_BT}} 
$$


Now we transform to polar coordinates and obtain, the following relation :


$$
\boxed{ f(v)=4\pi \left(\frac{m}{2\pi k_BT}\right)^{3/2} v^2e^{-\frac{mv^2}{2k_BT}} }
$$

### Pressure and the virial equation

- Ordinary, we define pressure as 

$$
P = \frac{F}{A}
$$

But most bulk MD simulations use periodic boundary conditions, meaning there are no physical container walls. We calculate pressure using the ***virial equation***. 

$$
P = \frac{2K}{3V} + \frac{1}{3V} \Sigma_{i<j}  \vec{r_{ij}} \cdot \vec{F_{ij}} 
$$

it has two contributions :
1. The ***kinetic contribution*** -

$$
P_{kinetic} = \frac{2K}{3V}
$$

using

$$
2K = N_f k_B T
$$

we get 

$$
P_{kinetic} = \frac{N_fk_BT}{3V}
$$

for unconstrained particles, $N_f = 3N$ , giving the ***ideal gas equation***.

2. The ***interaction contribution*** -

$$
P_{virial} =  \frac{1}{3V} \Sigma_{i<j}  \vec{r_{ij}} \cdot \vec{F_{ij}}
$$

if $\vec{r_{ij}} \cdot \vec{F_{ij}} \gt 0$ , then ***Repulsion*** 
if $\vec{r_{ij}} \cdot \vec{F_{ij}} \lt 0$ , then ***Attraction***


### Statistical ensembles

- An ensemble describes the statistical conditions under which our system is simulated.
- There are three fundamental ensembles in MD

![](../../attachments/Pasted%20image%2020261211145035.png)

1. ***NVE*** ***( No. of particles, Volume, Energy) -*** ***Microcanonical ensemble*** 
	- Number of particles is constant.
	- Volume is constant.
	- Total energy is conserved

2. ***NVT ( No. of particles, Volume , Temperature ) - Canonical ensemble***
	-  The system can exchange energy with a thermal reservoir.
	- A computational mechanism called a ***thermostat*** maintains the target temperature statistically.
	- Total energy can fluctuate.

3. ***NPT ( No. of particles, Pressure, Temperature) - Isothermal-isobaric ensemble***
	- The simulation box can expand or contract.
	- We need a thermostat to control temperature and a ***barostat*** to control pressure.
	- This is useful when we want to determine the equilibrium density of a material at specified temperature and pressure.