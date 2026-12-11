"""Shared SageMath utilities for h14_witness, h15_witness and h22_witness.

Names and argument order follow Utils.ipynb, Heun form.ipynb and
Shimura Forms.ipynb where practical. Only functions used by the witnesses
are retained. Geometry and CM arithmetic are exact; plotted curves and
angle/area checks use floating point. He is numerical (not interval certified).
"""
from sage.all import (QQ, ZZ, QQbar, ComplexField, PolynomialRing, matrix,
                      vector, span, xgcd, factorial, floor, lcm)

__all__ = [
    'fractional_transform', 'ft', 'derivative_fractional_transform', 'fixed_point',
    'normalizes_order', 'cm_discriminant', 'degree', 'dim', 'period',
    'vanishing_order', 'c1', 'cg1', 'dγ', 'c_a', 'c_aγ', 'c_analytic',
    'heun_calc', 'heun_power', 'dτRatio', 'correspondence_derivative_ratio',
    'correspondence_heun_power', 'schwarzian', 'He', 'heun_coefficients',
    'projective_order', 'check_domain', 'domain_plot', 'check_paper_vertices',
    'upper_half_plane_geodesic',
]


def fractional_transform(A, z):
    a, b, c, d = A.list()
    return (a*z+b)/(c*z+d)


ft = fractional_transform


def derivative_fractional_transform(A, z):
    return A.det()/(A[1, 0]*z+A[1, 1])**2


def fixed_point(A):
    """The unique fixed point in the upper half plane of an elliptic matrix."""
    a, b, c, d = A.list()
    roots = PolynomialRing(QQbar, 'Z')([-b, d-a, c]).roots(multiplicities=False)
    return next(z for z in roots if z.imag() > 0)


def normalizes_order(elt, order):
    basis = matrix(QQ, [q.coefficient_tuple() for q in order.basis()]).transpose()
    images = matrix(QQ, [(elt*q*elt.inverse()).coefficient_tuple()
                         for q in order.basis()]).transpose()
    A = basis.inverse()*images
    return all(a in ZZ for a in A.list()) and abs(A.det()) == 1


def cm_discriminant(elt, order):
    """Return (generator, discriminant) of Q(elt) intersect order.

    This also works for elt outside order. It avoids mistaking the
    characteristic discriminant of a nonprimitive elt for the CM discriminant.
    """
    field = span(QQ, [vector(QQ, [1, 0, 0, 0]), vector(QQ, elt.coefficient_tuple())])
    assert field.dimension() == 2
    lattice = order.free_module().intersection(field)
    basis = [elt.parent()(v) for v in lattice.basis()]
    disc = matrix(QQ, [[(a*b).reduced_trace() for a in basis] for b in basis]).det()
    a, b = lattice.coordinate_vector(vector(QQ, [1, 0, 0, 0]))
    gcd, s, t = xgcd(ZZ(a), ZZ(b))
    assert gcd == 1 and disc < 0
    omega = -t*basis[0]+s*basis[1]
    assert omega.reduced_trace()**2-4*omega.reduced_norm() == disc
    return omega, disc


# og = ([(elliptic order, multiplicity), ...], genus), as in Shimura Forms.
def degree(k, og):
    orders, genus = og[:2]
    return QQ(k)/2*(2*genus-2+sum(n*(1-QQ(1)/e) for e, n in orders))


def dim(o, g, k):
    return g if k == 2 else (k-1)*(g-1)+sum(n*floor(QQ(k)*(1-QQ(1)/e)/2) for e, n in o)


def period(og):
    orders, genus = og[:2]
    p = lcm([((1-QQ(1)/e)/2).denominator() for e, n in orders])
    return p, p*(genus-1)+sum(p*n*(1-QQ(1)/e)/2 for e, n in orders)


def vanishing_order(og, k):
    return [(e, (e-1)*QQ(k)/2-e*floor(QQ(k)*(1-QQ(1)/e)/2)) for e, n in og[0]]


def cg1(γ, z, weight):
    """Geometric factor without the derivative: ((gamma*z-zbar)/(z-zbar))^k."""
    return ((ft(γ, z)-z.conjugate())/(z-z.conjugate()))**weight


def dγ(γ, z, k):
    if k % 2:
        raise ValueError('The witnesses use even integral weights')
    return derivative_fractional_transform(γ, z)**(k//2)


def c1(γ, z, weight):
    """Geometric factor including gamma'(z)^(-k/2), as in Heun form.ipynb."""
    return cg1(γ, z, weight)/dγ(γ, z, weight)


def c_a(η, w, p, mform, r0, s, k, t):
    """Base coefficient after cancelling (Dt_level)^(k/2).

    mform(t)*(Dt)^(k/2), t=eta(t_level), eta has a zero of order r0 at p.
    The base lift is unramified in t_level. mform has a pole of order s at 0.
    """
    half = k//2
    if k % 2 or (r0-1)*half != s*r0:
        raise ValueError('Incompatible weight, elliptic order and pole order')
    assert η(p) == 0
    assert all(η.derivative(j)(p) == 0 for j in range(1, r0))
    mval = (mform*t**s)(0)
    assert mval != 0 and η.derivative(r0)(p) != 0
    return mval*r0**half/factorial(r0)**(half-s)*η.derivative(r0)(p)**(half-s)


def c_aγ(η, w, p, mform, k, t):
    return mform(η(w(p)))*(w.derivative()(p)*η.derivative()(w(p)))**(k//2)


def c_analytic(η, w, p, mform, r0, s, k, t):
    return c_aγ(η, w, p, mform, k, t)/c_a(η, w, p, mform, r0, s, k, t)


def heun_power(ca, γ, z, k):
    """Combine an algebraic ratio of transformed forms with the geometry.

    'ansk' is H^k. 'ans' is its principal algebraic k-th root; selecting the
    analytic continuation branch remains the caller's responsibility.
    """
    cg = c1(γ, z, k)
    value = ca*cg
    return dict(ca=ca, cg=cg, cg1=cg1(γ, z, k), ansk=value,
                ans=QQbar(value)**(QQ(1)/k))


def heun_calc(name, ρ, γ, z, k, η, w, p, mform, r0, s, t):
    """Same signature/result keys as the notebook helper, without debug prints."""
    ca = c_analytic(η, w, p, mform, r0, s, k, t)
    return heun_power(ca, ρ(γ), z, k)


def dτRatio(modularPoly, λ, z, τz, τw):
    """Dt(lambda*z)/Dt(z) at an unramified point; X is source, Y is target."""
    X, Y = modularPoly.parent().gens()
    Fx = modularPoly.derivative(X)(τz, τw)
    Fy = modularPoly.derivative(Y)(τz, τw)
    return -Fx/(Fy*derivative_fractional_transform(λ, z))


def correspondence_derivative_ratio(Ψ, X, Y, source, target):
    """D(t*gamma)^2/(2 D^2t) at a double zero of t at the basepoint."""
    assert Ψ(source, target) == Ψ.derivative(Y)(source, target) == 0
    Fx, Fyy = Ψ.derivative(X)(source, target), Ψ.derivative(Y, 2)(source, target)
    assert Fx != 0 and Fyy != 0
    return -Fx/(2*Fyy)


def correspondence_heun_power(γ, z, k, mform, t, target, dtratio, s):
    """Heun power from a ramified correspondence (the D=22 calculation).

    For k=4s and mform=t^(-s)*g(t), g(0)!=0, the analytic factor is
    mform(target)/g(0) * (-Psi_X/(2 Psi_YY))^s.
    """
    assert k == 4*s
    ca = mform(target)/(mform*t**s)(0)*dtratio**s
    return heun_power(ca, γ, z, k)


def schwarzian(a, b, t=None):
    """2a'-a^2-4b, with the sign convention of Heun form.ipynb.

    For y''+p*y'+r*y=0 pass a=-p, b=-r: the result is 4Q.
    """
    derivative = a.derivative() if t is None else a.derivative(t)
    return 2*derivative-a*a-4*b


def heun_coefficients(params, t):
    a, q, alpha, beta, gamma, delta = params
    epsilon = alpha+beta+1-gamma-delta
    return (gamma/t+delta/(t-1)+epsilon/(t-a),
            (alpha*beta*t-q)/(t*(t-1)*(t-a)))


def projective_order(A, max_order=12):
    M = matrix.identity(A.base_ring(), 2)
    for n in range(1, max_order+1):
        M *= A
        if M[0, 1] == M[1, 0] == 0 and M[0, 0] == M[1, 1] != 0:
            return n
    raise ValueError('Projective order exceeds search range')


def check_paper_vertices(vertices, coordinates, tolerance=5e-14):
    """Check exact vertices against the rounded coordinates in the TeX figure."""
    for z, (x, y) in zip(vertices, coordinates, strict=True):
        assert abs(float(z.real())-float(x)) < tolerance
        assert abs(float(z.imag())-float(y)) < tolerance


def upper_half_plane_geodesic(z0, z1, samples=160):
    """Sample a vertical line or a circle orthogonal to the real axis."""
    import math
    x0, x1 = z0.real(), z1.real()
    if x0 == x1:
        return [(float(x0), float(z0.imag()+(z1.imag()-z0.imag())*QQ(j)/(samples-1)))
                for j in range(samples)]
    center = ((z1*z1.conjugate())-(z0*z0.conjugate()))/(2*(x1-x0))
    radius = abs(z0-center)
    center, radius = float(center.real()), float(radius)
    a = math.atan2(float(z0.imag()), float(x0)-center)
    b = math.atan2(float(z1.imag()), float(x1)-center)
    return [(center+radius*math.cos(a+(b-a)*j/(samples-1)),
             radius*math.sin(a+(b-a)*j/(samples-1))) for j in range(samples)]


def check_domain(vertices, pairings, orders, angles_over_pi, area_over_pi, cycles=()):
    """Exact side-pairing endpoints/orders, plus numerical angles and area.

    pairings = [(name,matrix,(source indices),(target indices)),...]. These
    checks witness the supplied presentation; discreteness/fundamentality
    uses the geometric presentation cited by the manuscript.
    """
    import math
    for name, A, sources, targets in pairings:
        assert A.det() > 0
        assert all(ft(A, vertices[i]) == vertices[j] for i, j in zip(sources, targets, strict=True))
    for name, A, order in orders:
        assert projective_order(A) == order

    def tangent(z, w):
        if z.real == w.real:
            return 1j if w.imag > z.imag else -1j
        center = (abs(w)**2-abs(z)**2)/(2*(w.real-z.real))
        return (1j if w.real < z.real else -1j)*(z-center)/abs(z-center)

    points = [complex(float(z.real()), float(z.imag())) for z in vertices]
    angles = []
    for j, z in enumerate(points):
        dot = tangent(z, points[j-1]).conjugate()*tangent(z, points[(j+1) % len(points)])
        angles.append(math.atan2(abs(dot.imag), dot.real)/math.pi)
    assert all(b is None or abs(a-float(b)) < 1e-11
               for a, b in zip(angles, angles_over_pi, strict=True)), angles
    for indices, order in cycles:
        assert abs(sum(angles[j] for j in indices)-2/order) < 1e-11
    area = len(vertices)-2-sum(angles)
    assert abs(area-float(area_over_pi)) < 1e-11
    print('Exact side pairings:', ', '.join(p[0] for p in pairings))
    print('Angles / pi:', [round(a, 12) for a in angles], '; area / pi =', area_over_pi)
    return angles, area


def domain_plot(vertices, labels, quadrilaterals, title, limits, offsets=None):
    """Draw the manuscript's white and gray geodesic quadrilaterals."""
    import matplotlib.pyplot as plt
    from matplotlib.patches import Polygon
    figsize = (9, 6) if limits[1]-limits[0] > limits[3]-limits[2] else (6, 7)
    fig, ax = plt.subplots(figsize=figsize)
    for indices, color in zip(quadrilaterals, ('white', '#cecece'), strict=True):
        boundary = []
        for j, i in enumerate(indices):
            boundary += upper_half_plane_geodesic(vertices[i], vertices[indices[(j+1) % len(indices)]])
        ax.add_patch(Polygon(boundary, closed=True, facecolor=color, edgecolor='#243143', linewidth=1.35))
    if offsets is None:
        offsets = [(5, 6)]*len(vertices)
    for z, label, offset in zip(vertices, labels, offsets, strict=True):
        x, y = float(z.real()), float(z.imag())
        ax.plot(x, y, '.', color='#111827', markersize=5)
        ax.annotate(label, (x, y), xytext=offset, textcoords='offset points', fontsize=11)
    ax.axhline(0, color='#777777', linewidth=.7)
    ax.axvline(0, color='#999999', linewidth=.6)
    ax.set(xlim=limits[:2], ylim=limits[2:], xlabel=r'$\mathrm{Re}\,z$', ylabel=r'$\mathrm{Im}\,z$', title=title)
    ax.set_aspect('equal', adjustable='box')
    ax.spines[['top', 'right']].set_visible(False)
    fig.tight_layout()
    plt.close(fig)  # callers display explicitly, avoiding duplicate inline plots
    return fig


def _heun_continue(mp, params, target, waypoints, max_terms, max_steps):
    """Taylor continuation; mp is an independent mpmath context."""
    a, q, alpha, beta, gamma, delta = params
    epsilon = alpha + beta + 1 - gamma - delta
    ab = alpha * beta
    if a == 0 or a == 1:
        raise ValueError("a must differ from 0 and 1")
    if gamma.imag == 0 and gamma.real <= 0 and gamma.real == mp.floor(gamma.real):
        raise ValueError("gamma must not be 0, -1, -2, ...")
    if target == 0 and not waypoints:
        return mp.mpc(1)

    vertices = [mp.mpc(0)] + list(waypoints) + [target]
    # Check the whole path before starting. A path through a singularity
    # requires a detour chosen by the caller, since that chooses the branch.
    for j, (start, end) in enumerate(zip(vertices, vertices[1:])):
        h = end - start
        if h == 0:
            continue
        for singularity in ([mp.mpc(1), a] if j == 0 else [mp.mpc(0), mp.mpc(1), a]):
            u = ((singularity - start) / h).real
            u = max(mp.mpf(0), min(mp.mpf(1), u))
            distance = abs(singularity - (start + u*h))
            scale = max(abs(start), abs(singularity), abs(u*h))
            if distance <= 32*mp.eps*scale:
                raise ValueError("Path meets a singularity; supply detours using path=[...]")

    def step(center, h, y=None, dy=None):
        # A(x)y'' + B(x)y' + C(x)y = 0, x=t-center.
        c = center
        A0 = c*(c-1)*(c-a)
        A1 = 3*c*c - 2*(1+a)*c + a
        A2 = 3*c - 1 - a
        B0 = gamma*(c-1)*(c-a) + delta*c*(c-a) + epsilon*c*(c-1)
        B1 = gamma*(2*c-1-a) + delta*(2*c-a) + epsilon*(2*c-1)
        B2 = gamma + delta + epsilon
        C0 = ab*c - q
        v = [mp.mpc(1)] if center == 0 else [y, dy]
        power = mp.mpc(1) if center == 0 else h
        total = v[0] if center == 0 else y + dy*h
        dtotal = mp.mpc(0) if center == 0 else dy
        small = 0
        # Require a substantial initial order as well as a small tail.
        min_terms = mp.prec + 16
        tolerance = mp.eps / 256
        for n in range(len(v), max_terms + 1):
            if center == 0:
                k = n-1
                value = (q + k*((k-1+gamma)*(1+a) + a*delta + epsilon))*v[k]
                if k:
                    value -= (k-1+alpha)*(k-1+beta)*v[k-1]
                value /= a*n*(k+gamma)
            else:
                k = n-2
                value = (A1*k*(k+1) + B0*(k+1))*v[k+1]
                value += (A2*k*(k-1) + B1*k + C0)*v[k]
                if k:
                    value += ((k-1)*(k-2) + B2*(k-1) + ab)*v[k-1]
                value /= -A0*n*(n-1)
            v.append(value)
            power *= h
            term = value*power
            dterm = n*term/h
            total += term
            dtotal += dterm
            small = small+1 if (abs(term) <= tolerance*max(1, abs(total))
                               and abs(dterm) <= tolerance*max(1, abs(dtotal))) else 0
            if n >= min_terms and small >= 8:
                return total, dtotal
        raise ArithmeticError("Taylor series did not converge; increase max_terms")

    center = mp.mpc(0)
    y, dy = mp.mpc(1), q/(a*gamma)
    steps = 0
    for end in vertices[1:]:
        while center != end:
            steps += 1
            if steps > max_steps:
                raise ArithmeticError("Too many continuation steps; check path or increase max_steps")
            radius = (min(1, abs(a)) if center == 0 else
                      min(abs(center), abs(center-1), abs(center-a)))
            h = end-center
            last = abs(h) <= radius/4
            if not last:
                h *= (radius/4)/abs(h)
            y, dy = step(center, h, y, dy)
            new_center = end if last else center+h
            if new_center == center:
                raise ArithmeticError("Step underflow; increase precision or move path away from singularities")
            center = new_center
    return y


def He(a, q, alpha, beta, gamma, delta, t, prec=100, path=None,
       max_terms=10000, max_steps=10000):
    """Return He(a,q,alpha,beta,gamma,delta;t) in ComplexField(prec).

    prec is the requested precision in BITS. Use exact Sage inputs, or inputs
    already known to sufficient precision. The local analytic solution has
    H(0)=1 and H'(0)=q/(a*gamma). We require a != 0,1 and
    gamma not in {0,-1,-2,...}.

    The default continuation follows the straight segment 0 -> t. Optional
    path contains intermediate vertices: the route is 0 -> path[0] -> ... -> t.
    All segments must avoid 0,1,a after leaving 0. Endpoints 1,a are excluded,
    even if a particular solution has a finite limit there. Different routes
    can give different branches. A closed continuation ending at 0 is excluded.

    Computation uses guard bits, a Taylor-tail stopping criterion, and a
    comparison at increased working precision. This is not a certified error
    bound; very ill-conditioned parameter choices may require more precision.
    """
    from sage.all import ComplexField
    from mpmath import mp as global_mp

    prec, max_terms, max_steps = int(prec), int(max_terms), int(max_steps)
    if prec < 16 or max_terms < 32 or max_steps < 1:
        raise ValueError("Require prec >= 16, max_terms >= 32, max_steps >= 1")
    path = [] if path is None else list(path)
    previous = None
    for attempt in range(4):
        workprec = prec + 40*(2**attempt)
        CC = ComplexField(workprec)
        mp = global_mp.clone()
        mp.prec = workprec

        def convert(value):
            value = CC(value)
            result = mp.mpc(str(value.real()), str(value.imag()))
            if not mp.isfinite(result):
                raise ValueError("All parameters and path vertices must be finite")
            return result

        params = [convert(x) for x in (a, q, alpha, beta, gamma, delta)]
        result = _heun_continue(mp, params, convert(t), [convert(x) for x in path],
                                max_terms, max_steps)
        if previous is not None:
            old = mp.mpc(previous)
            if abs(result-old) <= mp.ldexp(max(1, abs(result)), -prec-8):
                return ComplexField(prec)(str(result.real), str(result.imag))
        previous = result
    raise ArithmeticError("Precision check failed; increase prec and check input precision/path")
