### What is Molecular Dynamics

- Molecular Dynamics (MD) is a computational technique in which we simulate the motion and interactions of atoms and molecules over time.
- FEM - refers to the continuum approach whereas MD refers to the atomistic approach to see the same thing.
- Two atoms can interact in following manner : 
	1. ***Repulsion*** : When atoms become too close, overlapping electron clouds produce strong repulsion.
	2. ***Attraction*** : At suitable larger separations, attractive interactions pull atoms towards each other.
	3. ***Equilibrium*** : At a particular separation, the attractive and repulsive contributions balance.
- Governing equation :

$$
\vec{F_{i}} = m_{i} \vec{a_{i}}  \implies m_{i}  \frac{d^2 \vec{r_{i}}}{dt^2} = \vec{F_{i}}
$$
 
- But how do we calculate forces? Using a potential energy function:

$$
U = U(\vec{r}_1, \vec{r}_2, \dots, \vec{r}_N), \qquad \vec{F}_i = -\nabla_i U
$$

where

$$
\nabla_i U = \begin{bmatrix}
\dfrac{\partial U}{\partial x_i} \\
\dfrac{\partial U}{\partial y_i} \\
\dfrac{\partial U}{\partial z_i}
\end{bmatrix}
$$
- We use different types of force fields for different applications

| Force filed                | Application                    |
| -------------------------- | ------------------------------ |
| Lennard-Jones (LJ)         | Noble gases and simple liquids |
| Embedded Atom Method (EAM) | Metals                         |
| SPC/E                      | Water molecules                |
| OPLS-AA                    | Organic molecules and proteins |
> We will study these in detail later.

- For many atom systems the forces simply add according to the rules of vector addition, but the potentials for a pair of coupled equations

$$\vec{F_{i}} = \Sigma_{j \neq i}^N \vec{F_{ij}} \\
\\
U =\Sigma_{i=1}^N \Sigma_{j=i+1}^N U(\vec{r_{ij}})$$

  where,$$\vec{r_{ij}} = |\vec{r_{i}} - \vec{r_{j}}|$$  

|Method|Representation|Governing physics|
|---|---|---|
|DFT|Electrons and nuclei|Quantum mechanics|
|Classical MD|Individual atoms|Newtonian mechanics|
|Coarse-grained MD|Groups of atoms|Effective interactions|
|FEM|Continuous material|Continuum mechanics|

- What can MD calculate ? :
	1. Mechanical properties
	2. Thermodynamic properties
	3. Transport properties
	4. Molecular structure

- Limitations :
	1. Accuracy depends strongly one the chosen force field
	2. Ordinary nonreactive force fields cannot describe chemical bond formation and breaking
	3. Very small time steps make long-duration processes computationally expensive

- The fundamental MD algorithm : every MD engine is based on the following loop

![](../../attachments/Pasted%20image%2020261211102132.png)

