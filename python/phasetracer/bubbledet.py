"""Decay-rate prefactor from BubbleDet's one-loop functional determinant (optional).

The decay rate is Gamma = A exp(-S3/T). By default PhaseTracer uses the analytic
A = T^4 (S3/2piT)^{3/2}; BubbleDetPrefactor instead returns A = exp(-S1), the one-loop
functional determinant computed by BubbleDet (https://github.com/bubbledet/bubbledet) on
PhaseTracer's bounce. It is a callable for config.thermo_finder.prefactor_function:

    from phasetracer.bubbledet import BubbleDetPrefactor, SingleFieldAdapter, LightField

    class MyAdapter(SingleFieldAdapter):
        def light_fields(self, T):
            # the light (zero Matsubara mode) 3d fields besides the radial mode
            return [LightField("goldstone", spin=0,
                               mass_sq=lambda phi: self.model.get_scalar_debye_sq(phi, self.model.xi, T)[1])]

    prefactor = BubbleDetPrefactor(MyAdapter(model))
    config.thermo_finder.prefactor_function = prefactor
    ...
    print(prefactor.summary())

BubbleDet is not a dependency of PhaseTracer: `import phasetracer` never imports it, and this
module raises ImportError when it is missing. Install it with `pip install BubbleDet` (or
`pip install 'phasetracer[bubbledet]'`); phasetracer.bubbledet_available() checks for it.

The model-specific part is the adapter, which presents the model and a PhaseTracer bounce to
BubbleDet (see BubbleDetAdapter). SingleFieldAdapter covers single-scalar models exactly;
MultiFieldAdapter reduces a multi-field bounce to its tunnelling path, which is an approximation
(see its docstring). Either way a model usually only overrides light_fields.
"""

import abc
import math
import threading
import warnings
from typing import Callable, NamedTuple

import numpy as np
from scipy.interpolate import CubicSpline

try:
    from BubbleDet import BubbleConfig, BubbleDeterminant, ParticleConfig
except ImportError as exc:
    raise ImportError("phasetracer.bubbledet needs BubbleDet: pip install BubbleDet "
                      "(or pip install 'phasetracer[bubbledet]')") from exc

__all__ = ["BubbleDetAdapter", "SingleFieldAdapter", "MultiFieldAdapter", "LightField", "BubbleDetPrefactor",
           "analytic_prefactor"]

# np.trapz was renamed np.trapezoid in numpy 2.0
_trapezoid = getattr(np, "trapezoid", None) or np.trapz


def analytic_prefactor(T, S_over_T):
    """PhaseTracer's default prefactor, T^4 (S3/2piT)^{3/2}."""
    return T**4 * (S_over_T / (2. * math.pi))**1.5


class BubbleDetAdapter(abc.ABC):
    """Presents a model and a PhaseTracer bounce to BubbleDet; the interface BubbleDetPrefactor uses.

    BubbleDet's thermal (dim=3) determinant must be fed the 3d-normalised field
    phi3 = phi / sqrt(T) and potential V3 = V / T, so that its bounce action is S3/T --
    the zero-mode Jacobian depends on the field normalisation, and 4d-normalised input
    makes A too large by T^{3/2}. Masses squared are unchanged (V3'' = V'').

    Subclasses implement bubble_config and particles. action(bubble) must then reproduce
    PhaseTracer's S/T; BubbleDetPrefactor.summary() flags knots where it does not.
    """

    @abc.abstractmethod
    def bubble_config(self, T, result):
        """BubbleDet BubbleConfig in 3d units for the bounce in result (an ActionResult) at T."""

    @abc.abstractmethod
    def particles(self, T, bubble):
        """List of BubbleDet ParticleConfig for the fluctuating fields around bubble at T.

        The first should be the field carrying the translational and negative modes
        (zero_modes="Higgs"). Only light (zero Matsubara mode) 3d fields belong here, so
        fermions are absent.
        """

    @staticmethod
    def action(bubble):
        """S3/T from the 3d-normalised profile; must reproduce PhaseTracer's S/T."""
        R = np.asarray(bubble.R)
        integrand = R**2 * (0.5 * np.asarray(bubble.dPhi)**2 + bubble.V(np.asarray(bubble.Phi)))
        return 4. * math.pi * _trapezoid(integrand, R)

    def double_counted(self, T, det, particles):
        """(value, error) of the part of S1 that V(phi, T) already contains; (0, 0) by default.

        BubbleDetPrefactor subtracts it from BubbleDet's S1. det is the BubbleDeterminant and
        particles the list from particles(T, bubble).
        """
        return 0., 0.


class LightField(NamedTuple):
    """A light 3d field fluctuating around the bounce, for SingleFieldAdapter.light_fields.

    mass_sq(phi) is its mass squared at the 4d field vector phi (a numpy array of length n_scalars;
    for MultiFieldAdapter the point on the tunnelling path), so model methods such as
    get_scalar_debye_sq or get_vector_masses_sq can be used directly. spin is
    BubbleDet's: spin 1 counts dim-1 transverse polarisations (Landau gauge).
    """
    name: str
    spin: int
    mass_sq: Callable
    dof_internal: int = 1


class _SplinedAdapter(BubbleDetAdapter):
    """Machinery shared by SingleFieldAdapter and MultiFieldAdapter.

    The bounce has a single coordinate Phi (the field for one scalar, the distance along the
    tunnelling path for several); _field(x, T) maps its 3d-normalised value x to the 4d field
    vector. Functions of x are sampled on n_grid points spanning the profile plus a fraction
    margin on either side, and splined.

    subtract_local: PhaseTracer's V(phi, T) already contains every field's one-loop term,
    including the zero-mode piece -T m^3(phi) / 12pi of the thermal functions (with Debye masses
    if the model resums them). For a field fluctuating around the bounce, that piece is exactly
    the leading order of the derivative expansion of its determinant,
    -1/(12pi) Int d^3x [m^3(phi_b) - m^3(phi_F)], so adding the field to BubbleDet counts it
    twice; near TC it can grow to a sizeable fraction of S3/T. With subtract_local=True that
    leading order (BubbleDeterminant.findDerivativeExpansion) is subtracted for every particle
    except the bounce field (whose zero and negative modes have no derivative expansion), which
    leaves only their non-local part, the part V does not contain. This assumes the masses given
    to BubbleDet are those used in V. The bounce field's own loop in V is not subtracted.
    """

    def __init__(self, model, n_grid=200, margin=0.05, massless_threshold=1e-6, subtract_local=False):
        self.model = model
        self.n_grid = n_grid
        self.margin = margin
        self.massless_threshold = massless_threshold
        self.subtract_local = subtract_local

    def double_counted(self, T, det, particles):
        """With subtract_local, the leading-order derivative expansion of every particle but the bounce field."""
        if not self.subtract_local:
            return 0., 0.
        value, error = 0., 0.
        for particle in particles:
            if particle.zero_modes == "None":
                S1_local, S1_local_err = det.findDerivativeExpansion(particle)
                value += S1_local
                error += abs(S1_local_err)
        return value, error

    def light_fields(self, T):
        """Light 3d fields besides those the adapter adds itself, as a list of LightField. None by default."""
        return []

    def _field(self, x, T):
        raise NotImplementedError

    def profile(self, T, result):
        """Bounce profile in 3d units, with the origin r=0 prepended (BubbleDet needs it)."""
        prof = result.bubble_profile
        R = np.asarray(prof.R, dtype=float)
        Phi = np.asarray(prof.Phi, dtype=float)
        dPhi = np.asarray(prof.dPhi, dtype=float)
        if R[0] > 0.:
            # regularity at the origin: dPhi(0) = 0, Phi(0) = Phi(rmin) to leading order
            R = np.concatenate(([0.], R))
            Phi = np.concatenate(([Phi[0]], Phi))
            dPhi = np.concatenate(([0.], dPhi))
        return R, Phi / math.sqrt(T), dPhi / math.sqrt(T)

    def _grid(self, Phi3):
        """The sampling grid: the range of the profile plus a margin."""
        lo, hi = Phi3.min(), Phi3.max()
        pad = self.margin * ((hi - lo) or 1.)
        return np.linspace(lo - pad, hi + pad, self.n_grid)

    @staticmethod
    def _spline(grid, values):
        """Cubic spline through values on grid, returning a float for a scalar argument."""
        cs = CubicSpline(grid, values)

        def f(x):
            out = cs(x)
            return float(out) if np.ndim(out) == 0 else out

        return f

    def _sample(self, Phi3, values_of_phi3):
        """Cubic spline of values_of_phi3 on a grid spanning the profile plus a margin."""
        grid = self._grid(Phi3)
        return self._spline(grid, [values_of_phi3(x) for x in grid])

    def _particle(self, Phi3, W, spin, dof_internal=1):
        """ParticleConfig for a field with W(x), or None if it stays massless across the wall."""
        # a field that stays massless across the wall gives a degenerate determinant
        if np.max(np.abs(W(Phi3))) < self.massless_threshold:
            return None
        return ParticleConfig(W_Phi=W, spin=spin, dof_internal=dof_internal, zero_modes="None")

    def _light_particles(self, T, Phi3):
        """ParticleConfig for each of light_fields(T)."""
        particles = []
        for field in self.light_fields(T):
            W = self._sample(Phi3, lambda x, m2=field.mass_sq: m2(self._field(x, T)))
            particle = self._particle(Phi3, W, field.spin, field.dof_internal)
            if particle is not None:
                particles.append(particle)
        return particles


class SingleFieldAdapter(_SplinedAdapter):
    """BubbleDetAdapter for a model with a single scalar field.

    Builds the BubbleConfig from PhaseTracer's bounce profile and the model's V, dV_dx and
    d2V_dx2, in 3d units. The fluctuating fields are the radial field, with W = V'' and the
    translational and negative modes, plus whatever light_fields(T) returns; override that
    for your model. Fields that stay massless across the wall (|m^2| < massless_threshold)
    are skipped, since they give a degenerate determinant.

    The potentials and masses are sampled on n_grid points spanning the profile plus a
    fraction margin on either side, and splined. For subtract_local, see _SplinedAdapter: it
    removes the part of the light fields' determinants that V(phi, T) already contains.
    """

    def __init__(self, model, n_grid=200, margin=0.05, massless_threshold=1e-6, subtract_local=False):
        n_scalars = model.get_n_scalars()
        if n_scalars != 1:
            raise ValueError(f"SingleFieldAdapter needs a model with one scalar field, not {n_scalars}; "
                             "use MultiFieldAdapter for a multi-field model")
        super().__init__(model, n_grid=n_grid, margin=margin, massless_threshold=massless_threshold,
                         subtract_local=subtract_local)

    def _field(self, phi3, T):
        return np.array([math.sqrt(T) * phi3])

    def bubble_config(self, T, result):
        R, Phi3, dPhi3 = self.profile(T, result)
        phi_meta = Phi3[-1]
        V_meta = self.model.V(self._field(phi_meta, T), T)
        rt = math.sqrt(T)

        V3 = self._sample(Phi3, lambda x: (self.model.V(self._field(x, T), T) - V_meta) / T)
        dV3 = self._sample(Phi3, lambda x: self.model.dV_dx(self._field(x, T), T)[0] / rt)
        d2V3 = self._sample(Phi3, lambda x: self.model.d2V_dx2(self._field(x, T), T)[0, 0])

        return BubbleConfig(V3, phi_meta, R, Phi3, 3, dV=dV3, d2V=d2V3, dPhi=dPhi3)

    def particles(self, T, bubble):
        Phi3 = np.asarray(bubble.Phi)
        particles = [ParticleConfig(W_Phi=bubble.d2V, spin=0, dof_internal=1, zero_modes="Higgs")]
        return particles + self._light_particles(T, Phi3)


class _TunnellingPath:
    """phi(s): the field vector against the distance s along the tunnelling path, splined from
    PhaseTracer's (Profile1D.Phi, ActionResult.phi_for_profile).

    Profile points closer in s than min_spacing times the extent of the profile are dropped
    (the profile bunches up at the centre and the false vacuum), since nearly coincident knots
    make the spline's second derivative noisy.
    """

    def __init__(self, s, phi, min_spacing):
        s = np.asarray(s, dtype=float)
        phi = np.asarray(phi, dtype=float)
        if phi.ndim != 2 or len(phi) != len(s):
            raise ValueError("the bounce has no tunnelling path (ActionResult.phi_for_profile); "
                             "MultiFieldAdapter needs an action from path deformation")
        order = np.argsort(s, kind="stable")
        s, phi = s[order], phi[order]
        tol = min_spacing * (s[-1] - s[0])
        keep = [0]
        for i in range(1, len(s)):
            if s[i] - s[keep[-1]] > tol:
                keep.append(i)
        if keep[-1] != len(s) - 1:
            keep[-1] = len(s) - 1  # keep the end of the path (the false vacuum) exactly
        if len(keep) < 4:
            raise ValueError("degenerate tunnelling path: fewer than 4 distinct points along it")
        self.n = phi.shape[1]
        self._cs = CubicSpline(s[keep], phi[keep], axis=0)

    def __call__(self, s, nu=0):
        """phi(s), or its nu-th derivative with respect to s."""
        return self._cs(s, nu)


class MultiFieldAdapter(_SplinedAdapter):
    """BubbleDetAdapter for a model with several scalar fields, reduced to the tunnelling path.

    PhaseTracer's multi-field bounce (path deformation) is a one-field bounce in the distance s
    along the tunnelling path phi(s): Profile1D.Phi is s and ActionResult.phi_for_profile is
    phi(s). BubbleDet is given that one-field problem in 3d units (s3 = s / sqrt(T),
    V3 = V(phi(s)) / T), with the derivatives from the chain rule,

        dV/ds = grad V . phi',    d2V/ds2 = phi'^T H phi' + grad V . phi''

    (phi'' . grad V is the curvature of the path in field space). The fluctuating fields are
      - the longitudinal mode along the path: W = d2V/ds2, with the translational and negative modes;
      - with transverse_modes, the n - 1 modes orthogonal to the path: W = the eigenvalues, sorted, of
        the Hessian projected off the path, N^T H N with N an orthonormal basis orthogonal to phi'
        (transverse_modes may also be an int, to keep only that many of the lowest);
      - whatever light_fields(T) returns (mass_sq is evaluated at phi(s)); override that for your
        model, e.g. for Goldstone or gauge fields that are not among PhaseTracer's scalar fields.
    Fields that stay massless across the wall (|m^2| < massless_threshold) are skipped.
    subtract_local (see _SplinedAdapter) applies to the transverse modes and the light fields.

    This is an approximation. BubbleDet treats each fluctuation as decoupled with a W that depends
    only on the background, so it neglects
      - the mixing of the longitudinal and transverse modes, t^T H n, which is nonzero where the path
        curves;
      - for more than one transverse mode, the rotation of their eigenvectors along the path;
    and the sorted eigenvalues have kinks where they would cross. All of these vanish for a straight
    path and are small when the transverse modes are heavy compared with the inverse bubble size.
    For a single scalar SingleFieldAdapter is exact and simpler.

    bubble_config stores the path for the following particles call, which BubbleDetPrefactor makes
    under its lock; the adapter is otherwise not thread-safe.
    """

    def __init__(self, model, transverse_modes=True, n_grid=200, margin=0.05, massless_threshold=1e-6,
                 path_min_spacing=1e-4, subtract_local=False):
        super().__init__(model, n_grid=n_grid, margin=margin, massless_threshold=massless_threshold,
                         subtract_local=subtract_local)
        n_transverse = model.get_n_scalars() - 1
        if transverse_modes is True:
            transverse_modes = n_transverse
        elif transverse_modes is False:
            transverse_modes = 0
        if not 0 <= transverse_modes <= n_transverse:
            raise ValueError(f"transverse_modes must be between 0 and {n_transverse}, not {transverse_modes}")
        self.transverse_modes = transverse_modes
        self.path_min_spacing = path_min_spacing
        self._bounce = None

    def _field(self, s3, T):
        return np.asarray(self._bounce["path"](math.sqrt(T) * s3), dtype=float)

    @staticmethod
    def _transverse_basis(t):
        """Orthonormal basis (columns) of the directions orthogonal to the unit vector t."""
        q, _ = np.linalg.qr(np.column_stack([t, np.eye(len(t))]))
        return q[:, 1:]

    def bubble_config(self, T, result):
        R, Phi3, dPhi3 = self.profile(T, result)
        path = _TunnellingPath(np.asarray(result.bubble_profile.Phi, dtype=float),
                               list(result.phi_for_profile), self.path_min_spacing)
        self._bounce = {"T": T, "path": path}
        rt = math.sqrt(T)

        phi_meta = Phi3[-1]
        V_meta = self.model.V(self._field(phi_meta, T), T)

        grid = self._grid(Phi3)
        V3, dV3, d2V3, W_transverse = [], [], [], []
        for x in grid:
            s = rt * x
            phi = np.asarray(path(s), dtype=float)
            d1 = np.asarray(path(s, 1), dtype=float)
            d2 = np.asarray(path(s, 2), dtype=float)
            grad = np.asarray(self.model.dV_dx(phi, T), dtype=float)
            H = np.asarray(self.model.d2V_dx2(phi, T), dtype=float)
            V3.append((self.model.V(phi, T) - V_meta) / T)
            dV3.append(grad @ d1 / rt)
            d2V3.append(d1 @ H @ d1 + grad @ d2)
            if self.transverse_modes:
                N = self._transverse_basis(d1 / np.linalg.norm(d1))
                W_transverse.append(np.linalg.eigvalsh(N.T @ H @ N)[:self.transverse_modes])
        self._bounce["grid"] = grid
        self._bounce["W_transverse"] = np.asarray(W_transverse)

        return BubbleConfig(self._spline(grid, V3), phi_meta, R, Phi3, 3,
                            dV=self._spline(grid, dV3), d2V=self._spline(grid, d2V3), dPhi=dPhi3)

    def particles(self, T, bubble):
        if self._bounce is None or self._bounce["T"] != T:
            raise RuntimeError("MultiFieldAdapter.particles must follow bubble_config for the same bounce")
        Phi3 = np.asarray(bubble.Phi)
        particles = [ParticleConfig(W_Phi=bubble.d2V, spin=0, dof_internal=1, zero_modes="Higgs")]
        for k in range(self.transverse_modes):
            W = self._spline(self._bounce["grid"], self._bounce["W_transverse"][:, k])
            particle = self._particle(Phi3, W, spin=0)
            if particle is not None:
                particles.append(particle)
        return particles + self._light_particles(T, Phi3)


class BubbleDetPrefactor:
    """Callable for config.thermo_finder.prefactor_function returning A = exp(-S1).

    adapter is a BubbleDetAdapter (or any object with its bubble_config, particles and
    action methods). S1 is BubbleDet's determinant minus adapter.double_counted(...), the part
    already in V(phi, T) (zero unless the adapter subtracts it, e.g. subtract_local=True).

    Never raises: if BubbleDet fails at a temperature, the analytic prefactor is
    returned and the failure recorded. If exp(-S1) would overflow a double (near TC,
    where Gamma is negligible anyway) NaN is returned, so PhaseTracer drops the knot.
    Each call is logged in self.log.

    PhaseTracer calls this from several OpenMP threads; the lock keeps one BubbleDet
    evaluation at a time. The GIL alone does not, since numpy releases it, and BubbleDet
    temporarily turns warnings into errors through the process-wide warnings filters.
    """

    MAX_LOG_A = 700.  # exp(709) is the largest finite double

    def __init__(self, adapter, action_rtol=0.05, quiet=True):
        self.adapter = adapter
        self.action_rtol = action_rtol
        self.quiet = quiet
        self.log = []
        self._lock = threading.Lock()

    def __call__(self, T, S_over_T, result):
        with self._lock:
            return self._evaluate(T, S_over_T, result)

    def _evaluate(self, T, S_over_T, result):
        A_analytic = analytic_prefactor(T, S_over_T)
        entry = {"T": T, "S_over_T": S_over_T, "A_analytic": A_analytic, "fallback": False}
        try:
            with warnings.catch_warnings():
                if self.quiet:
                    warnings.simplefilter("ignore")
                bubble = self.adapter.bubble_config(T, result)
                entry["S_over_T_bubbledet"] = self.adapter.action(bubble)
                particles = self.adapter.particles(T, bubble)
                det = BubbleDeterminant(bubble, particles, thermal=True)
                S1_det, S1_err = det.findDeterminant()
                double_counted = getattr(self.adapter, "double_counted", None)
                S1_local, S1_local_err = double_counted(T, det, particles) if double_counted else (0., 0.)
            S1 = S1_det - S1_local
            if not math.isfinite(S1):
                raise ValueError(f"non-finite S1 = {S1}")
            A = math.exp(-S1) if -S1 < self.MAX_LOG_A else math.nan
            entry.update(S1=S1, S1_err=S1_err + abs(S1_local_err), S1_determinant=S1_det, S1_local=S1_local, A=A)
        except Exception as exc:  # noqa: BLE001 -- fall back rather than lose the knot
            entry.update(A=A_analytic, fallback=True, error=f"{type(exc).__name__}: {exc}")
        self.log.append(entry)
        return entry["A"]

    def summary(self):
        # S1 is net of 'S1 local', the part subtracted as already in V (see BubbleDetAdapter.double_counted)
        lines = [f"{'T':>12} {'S/T':>10} {'S/T (BD)':>10} {'S1':>11} {'S1 local':>11} {'A/A_analytic':>13}"]
        for e in sorted(self.log, key=lambda e: e["T"]):
            if e["fallback"]:
                lines.append(f"{e['T']:12.6g} {e['S_over_T']:10.4g}  fallback: {e['error']}")
                continue
            if math.isnan(e["A"]):
                lines.append(f"{e['T']:12.6g} {e['S_over_T']:10.4g} {e['S_over_T_bubbledet']:10.4g} "
                             f"{e['S1']:11.4g} {e['S1_local']:11.4g}  exp(-S1) overflows: knot dropped")
                continue
            flag = ""
            if abs(e["S_over_T_bubbledet"] / e["S_over_T"] - 1.) > self.action_rtol:
                flag = "  <- action mismatch"
            lines.append(f"{e['T']:12.6g} {e['S_over_T']:10.4g} {e['S_over_T_bubbledet']:10.4g} "
                         f"{e['S1']:11.4g} {e['S1_local']:11.4g} {e['A'] / e['A_analytic']:13.4g}{flag}")
        n_fail = sum(e["fallback"] for e in self.log)
        lines.append(f"{len(self.log)} BubbleDet calls, {n_fail} fell back to the analytic prefactor")
        return "\n".join(lines)
