>All the corresponding python implementation are present in ***03_numerical_integrators.ipynb*** in the code section


### What is an integrator ?

- We divide continuous time into discrete intervals of size $\Delta t$


![](../../attachments/Pasted%20image%2020261211151538.png)

At each time step, we calculate 

$$
t_n = n\Delta t
$$
$$
x_n = x(t_n)
$$
$$
v_n = v(t_n)
$$
An ***integrator*** is a numerical algorithm that takes us from the current state to the next state.

$$
\boxed{(x_n,v_n)\longrightarrow(x_{n+1},v_{n+1})}
$$

Different integrators approximate these expansions differently.

### Euler method

- Position update

$$
\boxed{x_{n+1}=x_n+v_n\Delta t}
$$
- Velocity update 

$$
\boxed{v_{n+1}=v_n+a_n\Delta t}
$$

- Why does Euler fails ? because  according to Euler we obtain :

$$
\boxed{E_n=E_0(1+\Delta t^2)^n}
$$

- ***Symplectic Euler*** : instead of updating position using the old velocity, we use the newly calculated velocity.

first we calculate velocity,
$$
\boxed{v_{n+1}=v_n+a_n\Delta t}
$$

Then , 

$$
\boxed{x_{n+1}=x_n+v_{n+1}\Delta t}
$$

### Velocity Verlet method

- From Taylor expansion, 

$$
x_{n+1}=x_n+v_n\Delta t+\frac12a_n\Delta t^2 
$$

- Deriving the velocity update, integrating the velocity acceleration relation we get

$$
v_{n+1}-v_n=\int_{t_n}^{t_{n+1}}a(t)\,dt
$$

here, we will use ***trapezoidal*** rule 

![](../../attachments/Pasted%20image%2020261211153727.png)

hence, 

$$
v_{n+1}=v_n+\frac{\Delta t}{2}(a_n+a_{n+1}) 
$$

Thus, together the ***velocity verlet*** equations :

$$
\boxed{ \begin{aligned} x_{n+1}&=x_n+v_n\Delta t+\frac12a_n\Delta t^2\\ a_{n+1}&=\frac{F(x_{n+1})}{m}\\ v_{n+1}&=v_n+\frac12(a_n+a_{n+1})\Delta t \end{aligned} } 
$$

### The kick-drift-kick formulation

- The implementation of velocity verlet equation takes place in the following way : 

![](../../attachments/Pasted%20image%2020261211154141.png)


### Comparing the three integrators


![](../../attachments/Pasted%20image%2020261211154810.png)

| Integrator       | Local error     | Global error    |
| ---------------- | --------------- | --------------- |
| Euler            | $O(\Delta t^2)$ | $O(\Delta t)$   |
| Symplectic Euler | $O(\Delta t^2)$ | $O(\Delta t)$   |
| Velocity Verlet  | $O(\Delta t^3)$ | $O(\Delta t^2)$ |

![](../../attachments/Pasted%20image%2020261211155043.png)

- We can see that Verlet converges rapidly and is already at a much lower absolute error to begin with.

### Time reversibility

- Suppose we simulate a particle forward in time. Then we reverse its velocity and continue simulating for the same duration.

Ideally, the particle should return to its starting position, with its initial velocity reversed.


![](../../attachments/Pasted%20image%2020261211155448.png)

![](../../attachments/Pasted%20image%2020261211155722.png)

This suggest that Velocity Verlet method is consistent with the time reversal property of newtons equations.


### Leapfrog method

- Similar to Verlet method, but the difference is that both velocity and positions are stored at different time points. 
- Positions are stored at integer time steps :

$$
x_0, x_1, x_2, ...
$$
- Velocities are stored at half time steps :

$$
v_{1/2}, v_{3/2} , v_{5/2}, ...
$$
![](../../attachments/Pasted%20image%2020261211160140.png)

Consider the acceleration at time $t_n$ 
using the central difference approximation 

$$
a_n\approx \frac{v_{n+1/2}-v_{n-1/2}}{\Delta t} 
$$

Rearranging, 

$$
\boxed{ v_{n+1/2}=v_{n-1/2}+a_n\Delta t }
$$
similarly,

$$
\boxed{x_{n+1}=x_n+v_{n+1/2}\Delta t} 
$$

### Choosing the time step


Consider the harmonic oscillator again:

$$
a=-\omega^2x
$$

The velocity Verlet position update is

$$
x_{n+1}=x_n+v_n\Delta t -\frac12\omega^2x_n\Delta t^2 
$$

Eliminating the velocities from consecutive updates gives

$$
x_{n+1}-2x_n+x_{n-1} =-\omega^2\Delta t^2x_n
$$

Therefore,

$$
x_{n+1}=(2-\omega^2\Delta t^2)x_n-x_{n-1}
$$
Assume a solution of the form

$$
x_n=\lambda^n 
$$
Substituting,

$$
\lambda^2-(2-\omega^2\Delta t^2)\lambda+1=0
$$


For bounded oscillatory solutions, the characteristic roots must lie on the unit circle.

This requires

$$
|2-\omega^2\Delta t^2|\lt2 
$$

which gives the practical stability condition

$$
\boxed{0 \lt \omega\Delta t\lt2}
$$
Hence,

$$
\boxed{\Delta t \lt\frac{2}{\omega}} 
$$

Since

$$
T=\frac{2\pi}{\omega} 
$$


we obtain

$$
\boxed{\Delta t \lt \frac{T}{\pi}}
$$



### Practical time steps in MD

![](../../attachments/Pasted%20image%2020261211161631.png)