> All the corresponding python implementation are present in ***01_first_simulation.ipynb*** in the code section

### Defining our physical system 

- Consider two ***argon*** atoms placed along the x-axis
- initial positions :

$$
x_{1} = 0 , \text{ and } x_{2} = 3.9 \text{ \AA} 
$$

- Both atoms are initially at rest :

$$
v_{1} = v_{2} = 0
$$

![](../../attachments/Pasted%20image%2020261211102825.png)

- Although two argon atoms do not ordinarily form a covalent bond, they experience weak attractive interactions.

| Parameter                          | Value                        |
| ---------------------------------- | ---------------------------- |
| Atomic mass \(m\)                  | 39.948 g/mol                 |
| Lennard-Jones parameter $(\sigma)$ | 3.405 Å                      |
| Well depth  $(\epsilon)$           | 0.01032 eV                   |
| Boltzmann constant $(k_B)$         | $8.617333\times10^{-5}$ eV/K |
| Time step $(\Delta t)$             | 0.002 ps                     |
| Number of steps                    | 4000                         |
### Potential Energy, Force & Equilibrium seperation

- We will use the Lennard-Jones potential:

$$
U(r) = 4 \epsilon \begin{bmatrix}(\frac{\sigma}{r})^{12} - (\frac{\sigma}{r})^6]\end{bmatrix}
$$

- It consists of two terms, positive oone corresponds to ***repulsion*** and negative one corresponds to ***attraction***. 
- Calculating the force :

$$
\begin{align}
\because F(r) &= -  \frac{dU }{dr} \\
\therefore F(r) &= \frac{24\epsilon}{r}\begin{bmatrix}2(\frac{\sigma}{r})^{12} - (\frac{\sigma}{r})^6]\end{bmatrix}
\end{align}
$$

- Finding the equilibrium separation: at $r_{min} $ the net force is 

$$
\therefore r_{min} = 2^{\frac{1}{6}} \sigma = 3.822 \text{ \AA}
$$

- Because of newtons third law, the forces on the atoms must be equal and opposite.

$$
\begin{align}
F_{1} &= - F(r) \\
F_{2} &= + F(r)
\end{align}
$$ Thus , 
$$
\begin{align}
m\frac{d^2x_{1}}{dt^2} &= - F(r) \\
m\frac{d^2x_{2}}{dt^2} &= + F(r)
\end{align}
$$


### Units in Molecular Dynamics
|Quantity|Unit|
|---|---|
|Distance|Å|
|Time|ps|
|Energy|eV|
|Mass|g/mol|
|Velocity|Å/ps|
|Acceleration|Å/ps²|
|Force|eV/Å|
- This gives a conversion factor of 9648.533 i.e. to obtain acceleration in meter per seconds, we need to multiply our obtained acceleration by this factor.

### Moving atoms : Velocity Verlet
- Suppose we know positions, velocities and accelerations at time t, and we want to obtain them at time $t + \Delta t$ . For this, we use an algorithm known as ***Velocity Verlet.***

![](../../attachments/Pasted%20image%2020261211105625.png)

> We will derive this later, for now just understand the sequence.

- Now lets move to python for implementation. ( check the ***01_first_simulation.ipynb*** file in the code folder) 

- What we see :
![](../../attachments/Pasted%20image%2020261211111933.png)

- We saw that the distance between atoms is oscillating with time, this happens because the atoms first experience attraction and come towards each other and reach the equilibrium distance but then they move further slightly which causes them to repel, this process continues and they behave like two masses connected with a ***spring.*** 

### Atoms as springs

- Expand the potential energy using Taylor's theorem around the equilibrium position

$$
 U(r)=U(r_0)+U'(r_0)(r-r_0) +\frac{1}{2}U''(r_0)(r-r_0)^2+\cdots 
$$


- since $r_{0}$ is the equilibrium separation, 

$$
U'(r_0) =0
$$
$$
U(r) \approx U(r_0)+\frac12 k(r-r_0)^2 
$$

where 

$$
k = U''(r_0)
$$ 

- Effective spring constant using Lennard-Jones potential :


 $$
U''(r)=4\epsilon \left[ 156\frac{\sigma^{12}}{r^{14}} -42\frac{\sigma^6}{r^8} \right]
$$

 
substituting the $r_0$ , it becomes , 


$$
k \approx \frac{57.146\epsilon}{\sigma^2}
$$ 

- Concept of reduced mass, since both atoms are moving we cannot treat one atom as a fixed wall
- From our equations,


$$
m\ddot{x}_1 = -F(r)
$$
$$
m\ddot{x}_2 = F(r)
$$


because , $r = x_2 - x_1$ 

$$
\ddot{r} = \ddot{x}_2 - \ddot{x}_1
$$$$
\ddot{r} = \frac{2F(r)}{m}
$$


therefore

$$
\frac{m}{2}\,\ddot{r} = F(r)
$$
we define the reduced mass

$$
\mu = \frac{m}{2}
$$


In general, for two masses

$$
\boxed{\mu = \frac{m_1 m_2}{m_1 + m_2}}
$$



- Theoretical vibration period : 

$$
\boxed{T = \pi \sqrt{\frac{\mu}{k}} }
$$


