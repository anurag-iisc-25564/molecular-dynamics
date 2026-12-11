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

