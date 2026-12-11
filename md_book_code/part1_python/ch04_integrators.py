"""
Chapter 4 - Integrating Newton's equations: why MD codes use Verlet.

Test problem: a mass on a spring (m = 1, k = 1). The exact answer is
x(t) = cos(t), v(t) = -sin(t), and the energy E = (v^2 + x^2)/2 = 0.5 forever.
"""
import numpy as np
import matplotlib.pyplot as plt
import bookstyle


def accel(x):
    return -x                          # F = -k x with k = m = 1


def euler(x, v, dt):                   # the "obvious" method
    return x + dt * v, v + dt * accel(x)


def symplectic_euler(x, v, dt):        # update v first, then x
    v = v + dt * accel(x)
    return x + dt * v, v


def velocity_verlet(x, v, dt):         # the MD workhorse
    v_half = v + 0.5 * dt * accel(x)
    x_new = x + dt * v_half
    return x_new, v_half + 0.5 * dt * accel(x_new)


def integrate(method, dt, t_end, x0=1.0, v0=0.0):
    n = int(round(t_end / dt))
    x, v = np.empty(n + 1), np.empty(n + 1)
    x[0], v[0] = x0, v0
    for i in range(n):
        x[i + 1], v[i + 1] = method(x[i], v[i], dt)
    return np.arange(n + 1) * dt, x, v


methods = {"Euler": euler, "symplectic Euler": symplectic_euler,
           "velocity Verlet": velocity_verlet}

# ---------------------------------------------- 1. energy over 10 periods
print("1) Energy after 10 periods (exact value 0.5), dt = 0.1")
fig, ax = plt.subplots(1, 2, figsize=(10, 3.4))
for n, (name, m) in enumerate(methods.items()):
    t, x, v = integrate(m, 0.1, 20 * np.pi)
    E = 0.5 * (x ** 2 + v ** 2)
    print(f"   {name:17s} E = {E[-1]:10.5f}")
    ax[0].plot(t, E, color=bookstyle.C[n], label=name)
ax[0].set_yscale("log")
ax[0].set(xlabel="time", ylabel="total energy (log scale)", ylim=(0.3, 500),
          title="Energy with dt = 0.1 (exact: 0.5)")
ax[0].legend(loc="upper left")

# ---------------------------------------------- 2. accuracy vs time step
print("\n2) Error in x at t = 10 versus time step")
print("   dt        Euler        Verlet     (Verlet error / dt^2)")
dts = np.array([0.2, 0.1, 0.05, 0.025, 0.0125])
err = {"Euler": [], "velocity Verlet": []}
for dt in dts:
    for name in err:
        t, x, v = integrate(methods[name], dt, 10.0)
        err[name].append(abs(x[-1] - np.cos(10.0)))
    print(f"   {dt:<8.4f}  {err['Euler'][-1]:.3e}    {err['velocity Verlet'][-1]:.3e}"
          f"    {err['velocity Verlet'][-1] / dt**2:.4f}")
for name in err:
    slope = np.polyfit(np.log(dts), np.log(err[name]), 1)[0]
    print(f"   {name}: error ~ dt^{slope:.2f}")
ax[1].loglog(dts, err["Euler"], "o-", color=bookstyle.C[0], label="Euler (slope 1)")
ax[1].loglog(dts, err["velocity Verlet"], "s-", color=bookstyle.C[2],
             label="velocity Verlet (slope 2)")
ax[1].set_xticks(dts, [f"{d:g}" for d in dts])
ax[1].minorticks_off()
ax[1].set(xlabel="time step dt", ylabel="error in x(t=10)",
          title="Halving dt: Euler error /2, Verlet error /4")
ax[1].legend()
fig.savefig("fig_ch04_integrators.png")

# ---------------------------------------------- 3. time reversibility
print("\n3) Run 1000 steps forward, flip the velocity, run 1000 steps back")
for name in ("Euler", "velocity Verlet"):
    x, v = 1.0, 0.0
    for _ in range(1000):
        x, v = methods[name](x, v, 0.1)
    v = -v
    for _ in range(1000):
        x, v = methods[name](x, v, 0.1)
    print(f"   {name:17s} back at x = {x:.12f}   (started at 1.0)")
print("\nsaved fig_ch04_integrators.png")
