import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.patches import FancyBboxPatch
import numpy as np
import os

OUT = os.path.dirname(os.path.abspath(__file__))
FIGDIR = os.path.join(OUT, "figs")
os.makedirs(FIGDIR, exist_ok=True)

plt.rcParams.update({"font.size": 11, "axes.titlesize": 12})

# ---------------------------------------------------------------
# Figure 1: Parallax geometry
# ---------------------------------------------------------------
fig, ax = plt.subplots(figsize=(6, 4.2))
sun = np.array([0, 0])
star = np.array([5.5, 0.3])
e1 = np.array([-1.2, 0.0])
e2 = np.array([1.2, 0.0])
ax.scatter(*sun, color="gold", s=200, zorder=5, edgecolor="k")
ax.text(0, -0.35, "Sun", ha="center")
ax.scatter(*e1, color="tab:blue", s=60, zorder=5)
ax.text(e1[0], e1[1]+0.15, "Earth\n(Jan)", ha="center", fontsize=9)
ax.scatter(*e2, color="tab:blue", s=60, zorder=5)
ax.text(e2[0], e2[1]+0.15, "Earth\n(Jul)", ha="center", fontsize=9)
ax.scatter(*star, color="white", s=120, zorder=5, edgecolor="k", marker="*")
ax.text(star[0]+0.15, star[1], "Nearby star", va="center")
theta = np.linspace(0, 2*np.pi, 200)
ax.plot(1.2*np.cos(theta), 1.2*np.sin(theta)*0.25, color="tab:blue", lw=1, alpha=0.4)
for e in (e1, e2):
    ax.plot([e[0], star[0]], [e[1], star[1]], color="gray", lw=1, ls="--")
ax.axvline(7.2, color="lightgray", lw=10, zorder=0)
ax.text(7.2, -0.35, "distant background\n(fixed quasars)", ha="center", fontsize=8, color="gray")
ax.annotate("", xy=(star[0]-0.6, star[1]+0.55), xytext=(star[0]-0.6, star[1]-0.1),
            arrowprops=dict(arrowstyle="<->", color="tab:red"))
ax.text(star[0]-1.1, star[1]+0.25, r"apparent shift $\propto \varpi$", color="tab:red", fontsize=9)
ax.set_xlim(-2, 8); ax.set_ylim(-1, 1.3)
ax.axis("off")
ax.set_title("Parallax: apparent wobble of a star against the\nfar background as Earth orbits the Sun")
fig.tight_layout()
fig.savefig(os.path.join(FIGDIR, "parallax.png"), dpi=170)
plt.close(fig)

# ---------------------------------------------------------------
# Figure 2: Proper motion
# ---------------------------------------------------------------
fig, ax = plt.subplots(figsize=(6, 4.2))
np.random.seed(3)
bg = np.random.uniform(-3, 3, size=(40, 2))
ax.scatter(bg[:, 0], bg[:, 1], s=8, color="lightgray")
t = np.linspace(0, 1, 6)
path = np.stack([-2 + 3.2*t, -1 + 1.8*t + 0.15*np.sin(4*t)], axis=1)
ax.plot(path[:, 0], path[:, 1], color="tab:red", lw=1.5, zorder=4)
for i, p in enumerate(path):
    ax.scatter(*p, color="tab:red", s=40-4*i, zorder=5)
ax.text(path[0, 0]-0.1, path[0, 1]-0.3, "epoch 1\n(~2014)", ha="center", fontsize=8)
ax.text(path[-1, 0]+0.1, path[-1, 1]+0.25, "epoch N\n(~2026+)", ha="center", fontsize=8)
ax.annotate(r"proper motion $\mu_\alpha,\mu_\delta$", xy=path[-1], xytext=(path[-1, 0]-1.3, path[-1, 1]-1.2),
            arrowprops=dict(arrowstyle="->", color="tab:red"))
ax.set_xlim(-3, 3); ax.set_ylim(-3, 3)
ax.axis("off")
ax.set_title("Proper motion: angular drift across the sky,\nmeasured against the fixed quasar frame over many epochs")
fig.tight_layout()
fig.savefig(os.path.join(FIGDIR, "propermotion.png"), dpi=170)
plt.close(fig)

# ---------------------------------------------------------------
# Figure 3: Galactocentric cylindrical coordinates
# ---------------------------------------------------------------
fig = plt.figure(figsize=(6.4, 4.6))
ax = fig.add_subplot(111, projection="3d")
th = np.linspace(0, 2*np.pi, 100)
for rr in [3, 5, 8]:
    ax.plot(rr*np.cos(th), rr*np.sin(th), 0, color="gray", lw=0.6, alpha=0.6)
ax.scatter(0, 0, 0, color="orange", s=120, label="Galactic Center")
sun_R = 8.1
ax.scatter(sun_R, 0, 0.02, color="gold", edgecolor="k", s=80, label="Sun")
star_R, star_phi, star_z = 8.3, 0.35, 0.3
ax.scatter(star_R*np.cos(star_phi), star_R*np.sin(star_phi), star_z, color="tab:red", s=60, label="local star")
ax.plot([0, star_R*np.cos(star_phi)], [0, star_R*np.sin(star_phi)], [0, 0], color="tab:red", lw=1, ls="--")
ax.plot([star_R*np.cos(star_phi)]*2, [star_R*np.sin(star_phi)]*2, [0, star_z], color="tab:red", lw=1, ls="--")
ax.text(star_R*np.cos(star_phi), star_R*np.sin(star_phi), star_z+0.15, "(R, phi, z)", fontsize=9)
ax.set_xlabel("x [kpc]"); ax.set_ylabel("y [kpc]"); ax.set_zlabel("z [kpc]")
ax.legend(loc="upper left", fontsize=8)
ax.set_title("Galactocentric cylindrical coordinates:\nR, phi (azimuth), z (height above the midplane)")
ax.view_init(elev=22, azim=-60)
fig.tight_layout()
fig.savefig(os.path.join(FIGDIR, "coords.png"), dpi=170)
plt.close(fig)

# ---------------------------------------------------------------
# Figure 4: Phase-space spiral toy simulation (raw vs. residual)
# ---------------------------------------------------------------
rng = np.random.default_rng(0)
N = 6000
z0 = rng.normal(0, 0.25, N)
vz0 = rng.normal(0, 18, N)

M = 4000
amp = np.abs(rng.normal(0.35, 0.12, M))
phase0 = rng.uniform(0, 2*np.pi, M)
nu0 = 70.0
nu = nu0 * (1.0 - 0.9*amp)
t_since_kick = 1.0
phase = phase0 + nu * t_since_kick
z_p = amp * np.cos(phase)
vz_p = amp * np.sin(phase) * 45.0

fig, axes = plt.subplots(1, 2, figsize=(9.5, 4.3))
axes[0].scatter(z0, vz0, s=1, color="lightgray")
axes[0].scatter(z_p, vz_p, s=1, color="lightgray")
axes[0].set_title("Raw (z, $v_z$) scatter:\nspiral hidden under the smooth background")
axes[0].set_xlabel("z [kpc]"); axes[0].set_ylabel(r"$v_z$ [km/s]")

allz = np.concatenate([z0, z_p]); allvz = np.concatenate([vz0, vz_p])
bins = 70
H, xedges, yedges = np.histogram2d(allz, allvz, bins=bins, range=[[-1.2, 1.2], [-70, 70]])


def box_blur(img, radius=5, passes=3):
    out = img.copy()
    for _ in range(passes):
        k = 2*radius+1
        padded = np.pad(out, radius, mode="edge")
        csum = np.cumsum(np.cumsum(padded, axis=0), axis=1)
        csum = np.pad(csum, ((1, 0), (1, 0)), mode="constant")
        H_, W_ = out.shape
        total = (csum[k:k+H_, k:k+W_] - csum[0:H_, k:k+W_]
                 - csum[k:k+H_, 0:W_] + csum[0:H_, 0:W_])
        out = total / (k*k)
    return out


H0 = box_blur(H, radius=5, passes=3)
with np.errstate(divide="ignore", invalid="ignore"):
    resid = (H - H0) / np.where(H0 > 0, H0, np.nan)
im = axes[1].imshow(resid.T, origin="lower", extent=[-1.2, 1.2, -70, 70], aspect="auto",
                     cmap="RdBu_r", vmin=-1, vmax=1)
axes[1].set_title(r"Residual $\Delta\rho=(\rho-\rho_0)/\rho_0$:\nthe winding spiral emerges")
axes[1].set_xlabel("z [kpc]"); axes[1].set_ylabel(r"$v_z$ [km/s]")
fig.colorbar(im, ax=axes[1], shrink=0.8, label=r"$\Delta\rho$")
fig.tight_layout()
fig.savefig(os.path.join(FIGDIR, "spiral.png"), dpi=170)
plt.close(fig)

# ---------------------------------------------------------------
# Figure 5: Processing pipeline flowchart
# ---------------------------------------------------------------
stages = [
    "Gaia Archive\nADQL query  (astroquery)",
    "Quality cuts & cross-match\n(RUWE, parallax S/N, RV availability)",
    "Spherical to Cartesian\n+ covariance propagation (Jacobian)",
    "Galactocentric transform\n(rotate + translate, astropy)",
    "Potential model -> action-angle\n(Staeckel approx. / galpy, AGAMA)",
    "Density residual map\n(KDE / convolution) in (z,vz) and (theta_z, J_z)",
    "Unwinding fit -> T, potential params\n(least squares / MCMC)",
]
fig, ax = plt.subplots(figsize=(6.6, 9.4))
ax.set_xlim(0, 10); ax.set_ylim(0, len(stages)+1)
ax.axis("off")
box_w, box_h = 8.6, 0.8
for i, s in enumerate(stages):
    y = len(stages) - i
    ax.add_patch(FancyBboxPatch((0.7, y-box_h/2), box_w, box_h,
                                 boxstyle="round,pad=0.02,rounding_size=0.08",
                                 linewidth=1.3, edgecolor="tab:blue", facecolor="#eaf2fb"))
    ax.text(0.7+box_w/2, y, s, ha="center", va="center", fontsize=9.0)
    if i < len(stages)-1:
        ax.annotate("", xy=(0.7+box_w/2, y-box_h/2-0.14), xytext=(0.7+box_w/2, y-box_h/2+0.02),
                     arrowprops=dict(arrowstyle="-|>", color="tab:blue", lw=1.6))
ax.set_title("End-to-end processing pipeline", fontsize=13)
fig.tight_layout()
fig.savefig(os.path.join(FIGDIR, "pipeline.png"), dpi=170)
plt.close(fig)

# ---------------------------------------------------------------
# Figure 6: KDE bandwidth illustration
# ---------------------------------------------------------------
rng2 = np.random.default_rng(5)
data = np.concatenate([rng2.normal(-1.0, 0.4, 800), rng2.normal(1.2, 0.3, 300)])
x_grid = np.linspace(-3, 3, 400)


def kde(data, x_grid, h):
    diffs = (x_grid[:, None] - data[None, :]) / h
    K = np.exp(-0.5*diffs**2) / np.sqrt(2*np.pi)
    return K.sum(axis=1) / (len(data)*h)


fig, axes = plt.subplots(1, 3, figsize=(10.2, 3.3), sharey=True)
settings = [(0.04, "h too small\n(undersmoothed, noisy)"),
            (0.35, "h well-chosen\n(bias/variance balanced)"),
            (1.3, "h too large\n(oversmoothed, biased)")]
for ax_, (h, label) in zip(axes, settings):
    ax_.hist(data, bins=60, density=True, color="lightgray", alpha=0.85)
    ax_.plot(x_grid, kde(data, x_grid, h), color="tab:red", lw=2)
    ax_.set_title(f"bandwidth h = {h}\n{label}", fontsize=9)
    ax_.set_xlabel("value")
axes[0].set_ylabel("density")
fig.suptitle("Kernel Density Estimation: bandwidth h controls the bias-variance trade-off", fontsize=11)
fig.tight_layout()
fig.savefig(os.path.join(FIGDIR, "kde_bandwidth.png"), dpi=170)
plt.close(fig)

# ---------------------------------------------------------------
# Figure 7: Action-angle unwinding (phase unwrapping analogy)
# ---------------------------------------------------------------
rng3 = np.random.default_rng(1)
Mb = 3000
amp_b = np.abs(rng3.normal(0.35, 0.13, Mb))
nu0_b = 70.0
nu_b = nu0_b * (1.0 - 0.9*amp_b)
theta0_b = rng3.normal(0, 0.15, Mb)
T_true = 3.35
theta_true = theta0_b + nu_b*T_true
theta_wrapped = np.mod(theta_true, 2*np.pi)

fig, axes = plt.subplots(1, 2, figsize=(10.2, 4.3))
axes[0].scatter(amp_b, theta_wrapped, s=3, color="tab:purple", alpha=0.5)
axes[0].set_title("Wrapped angle $\\theta_z$ (mod $2\\pi$) vs action $J_z$\n(identical math to phase unwrapping in InSAR/MRI)", fontsize=9.5)
axes[0].set_xlabel("$J_z$  (vertical action, arb. units)")
axes[0].set_ylabel(r"$\theta_z$ mod $2\pi$  [rad]")

axes[1].scatter(amp_b, theta_true, s=3, color="tab:green", alpha=0.5)
coeffs = np.polyfit(amp_b, theta_true, 1)
xx = np.linspace(amp_b.min(), amp_b.max(), 50)
axes[1].plot(xx, np.polyval(coeffs, xx), color="k", lw=1.3, ls="--")
axes[1].set_title("After unwrapping: a straight ridge\nslope encodes T = time since the impact", fontsize=9.5)
axes[1].set_xlabel("$J_z$  (vertical action, arb. units)")
axes[1].set_ylabel(r"unwrapped $\theta_z$  [rad]")
fig.tight_layout()
fig.savefig(os.path.join(FIGDIR, "unwrap.png"), dpi=170)
plt.close(fig)

print("All figures written to", FIGDIR)

# =================================================================
# Build the PDF
# =================================================================
from reportlab.lib.pagesizes import A4
from reportlab.lib.units import cm
from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
from reportlab.lib.enums import TA_CENTER
from reportlab.platypus import (SimpleDocTemplate, Paragraph, Spacer, Image,
                                 PageBreak, Table, TableStyle, ListFlowable, ListItem,
                                 Preformatted, KeepTogether)
from reportlab.lib import colors

styles = getSampleStyleSheet()
styles.add(ParagraphStyle(name="Center", parent=styles["Normal"], alignment=TA_CENTER))
styles.add(ParagraphStyle(name="Caption", parent=styles["Normal"], fontSize=9,
                           textColor=colors.gray, alignment=TA_CENTER, spaceAfter=10))
styles.add(ParagraphStyle(name="H1", parent=styles["Heading1"], spaceBefore=18, spaceAfter=8))
styles.add(ParagraphStyle(name="H2", parent=styles["Heading2"], spaceBefore=12, spaceAfter=6))
styles.add(ParagraphStyle(name="Body", parent=styles["Normal"], fontSize=10.3, leading=15, spaceAfter=8))
codestyle = ParagraphStyle(name="CodeBlock", parent=styles["Code"], fontSize=8.3, leading=10.6,
                            backColor=colors.whitesmoke, borderPadding=6, borderWidth=0.5,
                            borderColor=colors.lightgrey, spaceBefore=4, spaceAfter=10)

doc = SimpleDocTemplate(os.path.join(OUT, "Gaia_PhaseSpaceSpiral_DeepDive.pdf"),
                         pagesize=A4, topMargin=1.5*cm, bottomMargin=1.5*cm,
                         leftMargin=1.9*cm, rightMargin=1.9*cm)

S = []
B = styles["Body"]


def pre(code):
    return Preformatted(code, codestyle)


# ---------------- Title ----------------
S.append(Paragraph("From Gaia Photons to Dark Matter Constraints", styles["Title"]))
S.append(Paragraph("A deep dive into the measurement chain, the coordinate algebra, and the "
                    "algorithms behind the Milky Way phase-space spiral", styles["Center"]))
S.append(Spacer(1, 14))
S.append(Paragraph(
"This version goes beyond the physics summary and walks through the actual computational pipeline: "
"how each stage is implemented, which algorithm does the work, what its complexity and failure modes are, "
"and which real libraries (astroquery, astropy, galpy/AGAMA, numpy/scipy, emcee/numpyro) you would reach for. "
"Written for a software-engineering background with an undergraduate physics foundation, so the physics is "
"kept precise but the explanations lean on algorithmic/numerical analogies wherever they help.", B))

S.append(Image(os.path.join(FIGDIR, "pipeline.png"), width=10.5*cm, height=10.5*cm*9.4/6.6))
S.append(Paragraph("Figure 0: The full pipeline, stage by stage. Each box below gets its own section.", styles["Caption"]))

S.append(PageBreak())

# ---------------- 1. Measurement ----------------
S.append(Paragraph("1. Measurement: what Gaia outputs, and the algorithm that produces it", styles["H1"]))
S.append(Paragraph(
"Gaia does not take 'photos.' It continuously scans the sky with two telescopes feeding one focal plane, "
"recording, for each star crossing a CCD, a 1D along-scan position at a precise timestamp. A star is observed "
"this way tens to hundreds of times over the mission at different scan angles and epochs. Reconstructing a "
"star's 5 (or 6) astrometric parameters &#8212; position (&#945;,&#948;), parallax &#982;, proper motion "
"(&#956;<sub>&#945;*</sub>, &#956;<sub>&#948;</sub>), and optionally radial velocity &#8212; from this sparse, "
"1D, time-tagged stream is itself a serious computational problem.", B))

S.append(Paragraph("1.1 The Astrometric Global Iterative Solution (AGIS)", styles["H2"]))
S.append(Paragraph(
"Every single-direction measurement depends simultaneously on three unknowns you don't directly control: "
"(a) the star's astrometric parameters, (b) the satellite's exact attitude (pointing) at that instant, and "
"(c) instrument calibration (CCD geometry, basic-angle variations between the two telescopes). All three are "
"unknown and must be solved jointly from ~10<super>11</super> individual measurements of ~1.8 billion stars. "
"Written as a weighted least squares problem, the normal-equations matrix is far too large to invert directly "
"(it would be roughly 10<super>9</super> &#215; 10<super>9</super>). ESA's AGIS pipeline instead uses a "
"<b>block-iterative scheme</b>, structurally the same idea as block coordinate descent / Gauss-Seidel iteration "
"in numerical linear algebra:", B))
S.append(ListFlowable([
    ListItem(Paragraph("Freeze the attitude and calibration blocks, solve for all stars' astrometric parameters "
                        "independently (this part is 'embarrassingly parallel' &#8212; each star is a small "
                        "independent least-squares fit).", B)),
    ListItem(Paragraph("Freeze the (now updated) star parameters, re-solve for satellite attitude and calibration "
                        "(a smaller, but still large, linear system, solved with a preconditioned conjugate "
                        "gradient method).", B)),
    ListItem(Paragraph("Iterate the two steps until the whole system converges (in practice, on the order of "
                        "~6-10 outer iterations over the full multi-year dataset).", B)),
], bulletType="bullet", leftIndent=12))
S.append(Paragraph(
"If you have implemented anything like alternating least squares (recommender systems), EM for mixture models, "
"or block Gauss-Seidel for sparse linear systems, AGIS is the same family of algorithm applied to ~10<super>9</super> "
"unknowns. The published per-star uncertainties you download from the archive (parallax_error, "
"pmra_error, ... and their correlation coefficients) are literally the diagonal and off-diagonal entries of "
"the inverse normal matrix from this fit &#8212; i.e. a real covariance matrix, not independent error bars.", B))

S.append(Paragraph("1.2 Radial velocity: cross-correlation, not a single line measurement", styles["H2"]))
S.append(Paragraph(
"The onboard RVS spectrograph records a noisy spectrum around the Calcium triplet (~845-872 nm). To get a "
"single Doppler shift from a noisy, low-resolution spectrum, the pipeline cross-correlates the observed "
"spectrum against a library of synthetic template spectra (matched filtering): it computes "
"C(&#916;v) = &#8747; f_obs(&#955;) &#183; f_template(&#955; &#183; (1+&#916;v/c)) d&#955; over a grid of trial "
"velocity shifts &#916;v, and the shift that maximizes C is the best-fit radial velocity. This is the same "
"cross-correlation / matched-filter idea used in audio fingerprinting, GPS code acquisition, and radar "
"&#8212; maximize correlation against a known template, mod a free shift parameter.", B))

S.append(Paragraph("1.3 Why this matters downstream", styles["H2"]))
S.append(Paragraph(
"Two consequences follow directly from how the measurement is made, both of which shape the project: "
"(1) astrometric parameters have correlated, non-trivial covariance &#8212; treating parallax_error and "
"pmra_error as independent Gaussian noise is a simplification you should be explicit about; "
"(2) there is a known, small, direction- and color-dependent parallax zero-point offset from residual "
"calibration imperfections (the Lindegren et al. zero-point correction), which must be subtracted before the "
"parallax is trusted at the sub-10-microarcsecond level this project needs.", B))

S.append(PageBreak())

# ---------------- 2. Coordinate transform ----------------
S.append(Paragraph("2. From spherical measurements to a Cartesian 6-vector", styles["H1"]))
S.append(Paragraph(
"Gaia's raw output lives in spherical, Sun-centered coordinates. The physics (the vertical oscillator, the "
"potential &#934;(R,z)) is naturally expressed in Cartesian/cylindrical, Galaxy-centered coordinates. Getting "
"from one to the other is a two-stage composition of transforms &#8212; structurally identical to chaining "
"coordinate-frame transforms in robotics or 3D graphics (camera space &#8594; world space &#8594; some "
"reference frame).", B))

S.append(Paragraph("2.1 Stage A: spherical to Heliocentric Cartesian, with error propagation", styles["H2"]))
S.append(Paragraph(
"Distance d = 1/&#982; (parallax in arcsec gives parsecs), then standard spherical-to-Cartesian conversion for "
"position, and a separate (but related) conversion of (&#956;<sub>&#945;*</sub>, &#956;<sub>&#948;</sub>, "
"v<sub>r</sub>) into Cartesian velocity (v<sub>x</sub>, v<sub>y</sub>, v<sub>z</sub>) using the local tangent-"
"plane basis vectors at that star's sky position. This transform is nonlinear, so uncertainties don't just "
"carry over &#8212; they must be propagated via the Jacobian J of the transform f:", B))
S.append(pre(
"Sigma_cartesian = J . Sigma_observed . J^T\n"
"\n"
"#  Sigma_observed : 6x6 covariance of (ra, dec, parallax, pmra, pmdec, rv)\n"
"#                   as actually reported by Gaia (correlated!)\n"
"#  J               : Jacobian d(x,y,z,vx,vy,vz) / d(ra,dec,parallax,pmra,pmdec,rv)\n"
"#  Sigma_cartesian : propagated 6x6 covariance in Cartesian space"
))
S.append(Paragraph(
"This is exactly the linearized ('delta method') uncertainty propagation used in an Extended Kalman Filter's "
"predict step &#8212; if you've implemented EKF/UKF for sensor fusion or robot localization, this is the same "
"first-order covariance propagation, just applied once instead of recursively.", B))

S.append(Paragraph("2.2 Stage B: Heliocentric to Galactocentric (an affine transform chain)", styles["H2"]))
S.append(Paragraph(
"The second stage composes a rotation and a translation (and a velocity boost):", B))
S.append(ListFlowable([
    ListItem(Paragraph("Rotate from the ICRS equatorial frame into the Galactic frame (a fixed rotation matrix, "
                        "defined by the orientation of the Galactic plane on the sky &#8212; this is a published "
                        "constant 3x3 rotation matrix, analogous to a fixed sensor-to-body rotation in robotics).", B)),
    ListItem(Paragraph("Translate the origin from the Sun to the Galactic Center, using the Sun's galactocentric "
                        "distance R<sub>0</sub> (&#8776; 8.1-8.2 kpc) and height above the midplane z<sub>0</sub> "
                        "(&#8776; 20-25 pc) &#8212; both are externally measured calibration constants with their "
                        "own uncertainties that propagate into your final z, v_z.", B)),
    ListItem(Paragraph("Boost velocities into the frame co-rotating with the Galactic Center, i.e. subtract the "
                        "Sun's full velocity vector (its circular orbital speed plus its small 'peculiar velocity' "
                        "relative to the local standard of rest) &#8212; again an externally calibrated input, "
                        "not something this project derives itself.", B)),
], bulletType="bullet", leftIndent=12))
S.append(Image(os.path.join(FIGDIR, "coords.png"), width=11.5*cm, height=11.5*cm*4.6/6.4))
S.append(Paragraph("Figure 1: Galactocentric cylindrical coordinates (R, phi, z) &#8212; z is the quantity whose "
                    "oscillation produces the phase-space spiral.", styles["Caption"]))

S.append(pre(
"import astropy.coordinates as coord\n"
"import astropy.units as u\n"
"\n"
"c = coord.SkyCoord(\n"
"    ra=tbl['ra']*u.deg, dec=tbl['dec']*u.deg,\n"
"    distance=(tbl['parallax']*u.mas).to(u.pc, equivalencies=u.parallax()),\n"
"    pm_ra_cosdec=tbl['pmra']*u.mas/u.yr,\n"
"    pm_dec=tbl['pmdec']*u.mas/u.yr,\n"
"    radial_velocity=tbl['radial_velocity']*u.km/u.s,\n"
"    frame='icrs')\n"
"\n"
"galcen = c.transform_to(\n"
"    coord.Galactocentric(galcen_distance=8.122*u.kpc, z_sun=20.8*u.pc))\n"
"\n"
"R, phi, z = galcen.rho, galcen.phi, galcen.z          # cylindrical position\n"
"vR, vphi, vz = galcen.d_rho, galcen.d_phi, galcen.d_z  # cylindrical velocity"
))

S.append(PageBreak())

# ---------------- 3. Density estimation ----------------
S.append(Paragraph("3. Finding the signal: density estimation and residual maps", styles["H1"]))
S.append(Paragraph(
"The spiral is a small-contrast feature on top of a much larger smooth background. Revealing it is fundamentally "
"a <b>background-subtraction / contrast-enhancement</b> problem &#8212; the same operation as flat-field "
"correction in CCD photometry or radiography: divide (or subtract, relatively) a noisy signal by a smooth model "
"of 'what it would look like with no interesting structure.'", B))

S.append(Paragraph("3.1 Histogram binning: the baseline, and its bias-variance problem", styles["H2"]))
S.append(Paragraph(
"The simplest density estimator is a 2D histogram: discretize (z, v_z) into a grid and count stars per cell. "
"Bin width trades resolution against noise &#8212; narrow bins resolve fine structure but each cell has fewer "
"stars, so Poisson shot noise (&#963; = &#8730;N per cell) dominates; wide bins average the signal away. This is "
"the identical bias-variance trade-off you know from choosing histogram bins, decision-tree leaf size, or "
"smoothing-kernel width in any estimation problem.", B))

S.append(Paragraph("3.2 Kernel Density Estimation (KDE)", styles["H2"]))
S.append(Paragraph(
"KDE replaces hard bins with a smooth sum of kernels (e.g. Gaussians) centered on each data point:", B))
S.append(pre(
"rho_hat(x) = (1 / (N * h)) * sum_i  K( (x - x_i) / h )\n"
"\n"
"# K       : kernel function (commonly a Gaussian)\n"
"# h       : bandwidth -- the single most important hyperparameter\n"
"# N       : number of stars\n"
"# cost    : O(N * G) naive, for G evaluation-grid points\n"
"#           -> use FFT-based binned KDE (O(G log G)) or a dual-tree\n"
"#              algorithm (O(N log N)) for large samples"
))
S.append(Image(os.path.join(FIGDIR, "kde_bandwidth.png"), width=15.5*cm, height=15.5*cm*3.3/10.2))
S.append(Paragraph("Figure 2: Bandwidth selection is a bias-variance trade-off, exactly as in any smoothing / "
                    "regularization choice. Practical rules of thumb: Silverman's rule or Scott's rule for a "
                    "quick starting bandwidth, refined by k-fold cross-validation on held-out stars.", styles["Caption"]))

S.append(Paragraph("3.3 The residual map, and why it is literally a convolution", styles["H2"]))
S.append(Paragraph(
"To expose the spiral: compute the raw density &#961;(z,v_z) (fine binning or small-bandwidth KDE) and a smooth "
"reference &#961;<sub>0</sub>(z,v_z) (same data, heavily smoothed &#8212; large-bandwidth KDE, or equivalently a "
"Gaussian blur of the fine histogram, which is a 2D convolution, O(N log N) via FFT). The residual is:", B))
S.append(pre("delta_rho(z, v_z) = ( rho(z, v_z) - rho0(z, v_z) ) / rho0(z, v_z)"))
S.append(Image(os.path.join(FIGDIR, "spiral.png"), width=16*cm, height=16*cm*4.3/9.5))
S.append(Paragraph("Figure 3: Left: raw scatter, spiral invisible. Right: residual density reveals the winding "
                    "arms (toy simulation, not real data).", styles["Caption"]))

S.append(Paragraph("3.4 A more modern alternative: normalizing flows", styles["H2"]))
S.append(Paragraph(
"Binning/KDE both suffer from the curse of dimensionality once you go beyond 2D (e.g. modeling the full 6D "
"stellar distribution function at once, as recent papers do). A flow-based generative model learns an "
"<b>invertible</b>, differentiable map f<sub>&#952;</sub> (a stack of learned bijective layers, parameters "
"&#952;) from a simple base distribution (e.g. a standard multivariate Gaussian) to the data distribution:", B))
S.append(pre(
"log p_theta(x) = log p_base( f_theta(x) ) + log | det( d f_theta / dx ) |\n"
"\n"
"# trained by maximizing average log p_theta(x_i) over all stars x_i\n"
"# via stochastic gradient descent (Adam), exactly like training any\n"
"# other neural network -- the log-det-Jacobian term is what makes the\n"
"# density exact and tractable instead of merely a point estimate"
))
S.append(Paragraph(
"Once trained, p<sub>&#952;</sub> is a smooth, continuous, differentiable model of 'what the equilibrium Galaxy "
"should look like,' and the spiral shows up as wherever the real data systematically over/under-shoots this "
"model &#8212; the same anomaly-detection pattern as flagging outliers against a learned density model, just "
"applied to 6D stellar phase space (this is essentially what An, Naik, Evans & Burrage and related papers do).", B))

S.append(PageBreak())

# ---------------- 4. Action-angle & unwinding ----------------
S.append(Paragraph("4. Dynamics: action-angle variables and the unwinding algorithm", styles["H1"]))
S.append(Paragraph(
"Cartesian (z, v_z) is a poor coordinate system for quantitative work because the vertical oscillator is "
"anharmonic: &#957;<sub>z</sub> (the oscillation frequency) depends on the orbit's amplitude/energy. The right "
"coordinates are canonical <b>action-angle variables</b> (J<sub>z</sub>, &#952;<sub>z</sub>), in which "
"unperturbed motion is exactly linear in time:", B))
S.append(pre("theta_z(t) = theta_z(0) + nu_z(J_z) * t          #  J_z = const (adiabatic invariant)"))
S.append(Paragraph(
"J<sub>z</sub> is (up to normalization) the area enclosed by the orbit in (z,v_z) space &#8212; a conserved "
"'orbit label,' while &#952;<sub>z</sub> is the orbital phase, advancing at a rate that depends only on J_z. "
"This is the same conceptual move as moving from (position, velocity) to (amplitude, phase) for a general "
"nonlinear oscillator, or from Cartesian state to action-angle in classical mechanics / KAM theory.", B))

S.append(Paragraph("4.1 Computing (J_z, theta_z) from data, given a model potential", styles["H2"]))
S.append(ListFlowable([
    ListItem(Paragraph("<b>Exact / general:</b> numerically integrate the star's orbit forward and backward in "
                        "the assumed &#934;(R,z) using a symplectic integrator (e.g. leapfrog) &#8212; symplectic "
                        "methods matter here because generic RK4 slowly leaks energy over many periods, "
                        "corrupting the action; then J_z = (1/2&#960;) &#8750; v_z dz, a numerical line integral "
                        "over one full vertical oscillation.", B)),
    ListItem(Paragraph("<b>Fast / practical:</b> approximate &#934;(R,z) by a <b>St&#228;ckel potential</b> "
                        "&#8212; a special separable form for which (J_z, &#952;_z) have semi-analytic closed "
                        "forms (elliptic integrals), avoiding per-star orbit integration entirely. This is what "
                        "the <code>galpy</code> (<code>actionAngleStaeckel</code>) and <code>AGAMA</code> "
                        "libraries actually implement, using root-finding (Brent's method) for turning points "
                        "plus tabulated/interpolated integrals for speed.", B)),
], bulletType="bullet", leftIndent=12))
S.append(pre(
"from galpy.actionAngle import actionAngleStaeckel\n"
"from galpy.potential import MWPotential2014\n"
"\n"
"aAS = actionAngleStaeckel(pot=MWPotential2014, delta=0.45)\n"
"Jz, theta_z = aAS.actionsFreqsAngles(R, vR, vphi, z, vz)[2], \\\n"
"              aAS.actionsFreqsAngles(R, vR, vphi, z, vz)[5]"
))

S.append(Paragraph("4.2 The unwinding (straightening) algorithm", styles["H2"]))
S.append(Paragraph(
"The perturbation hits the disk at one moment, giving the affected stars a near-common phase "
"&#952;<sub>z</sub>&#8776;&#952;<sub>0</sub> at that instant. Afterwards, &#952;<sub>z</sub> evolves at the "
"amplitude-dependent rate &#957;<sub>z</sub>(J_z), so plotting &#952;<sub>z</sub> against J_z at the present "
"day traces out exactly: &#952;<sub>z</sub> = &#952;<sub>0</sub> + &#957;<sub>z</sub>(J_z)&#183;T (mod 2&#960;), "
"where T is the time elapsed since the impact. Because &#952;<sub>z</sub> is an angle, this relation wraps "
"around every 2&#960; &#8212; which is <b>exactly the phase-unwrapping problem</b> from interferometric radar "
"(InSAR), MRI phase imaging, and audio phase-vocoding.", B))
S.append(Image(os.path.join(FIGDIR, "unwrap.png"), width=16*cm, height=16*cm*4.3/10.2))
S.append(Paragraph("Figure 4: Left &#8212; the wrapped angle looks sawtooth/spiral-like (the actual spiral you "
                    "see in z, v_z is this pattern mapped back into Cartesian coordinates). Right &#8212; after "
                    "unwrapping, a clean straight ridge whose slope is T.", styles["Caption"]))
S.append(Paragraph(
"Standard unwrapping algorithms: for a single clean 1D sequence sorted by J_z, Itoh's algorithm (as implemented "
"in <code>numpy.unwrap</code>) simply adds/subtracts 2&#960; whenever consecutive samples jump by more than "
"&#960;. Real data is noisy and two-dimensional (binned in J_z, with a density-mode per bin rather than a clean "
"sequence), so published analyses use more robust variants: find the modal &#952;<sub>z</sub> per J_z bin "
"(1D peak/mode detection, e.g. via KDE on &#952;<sub>z</sub> within each bin), then apply a least-squares or "
"branch-cut 2D unwrapping method to stitch the per-bin modes into one continuous ridge before fitting the line.", B))
S.append(pre(
"# 1. Within narrow bins of J_z, find the modal (peak-density) theta_z\n"
"theta_mode = [mode_of_kde(theta_z[in_bin(Jz, b)]) for b in Jz_bins]\n"
"\n"
"# 2. Unwrap the sequence of modes (Itoh's algorithm)\n"
"theta_unwrapped = np.unwrap(theta_mode)\n"
"\n"
"# 3. Fit a straight line: slope = T (time since the impact)\n"
"slope, intercept = np.polyfit(nu_z(Jz_bins), theta_unwrapped, 1)\n"
"T_impact = slope"
))
S.append(Paragraph(
"The crucial inversion: this fit assumed a trial potential &#934; to compute &#957;<sub>z</sub>(J_z) in the "
"first place. Use the <i>wrong</i> potential and the ridge will not actually straighten &#8212; it keeps "
"curvature or extra scatter after unwrapping. So the residual curvature of the unwound ridge becomes your "
"<b>objective function for inferring the potential itself</b> (and hence the local dark matter density): sweep "
"or optimize over trial potentials, and the best one is whichever makes the ridge straightest.", B))

S.append(PageBreak())

# ---------------- 5. Inference ----------------
S.append(Paragraph("5. Statistical inference: fitting physical parameters with uncertainty", styles["H1"]))
S.append(Paragraph(
"Formalize stage 4's 'make the ridge straightest' idea as a proper parameter-estimation problem. Let "
"p = (&#961;<sub>DM</sub>, &#931;<sub>disk</sub>, flattening, T, ...) be the unknown parameters (local dark "
"matter density, disk surface density, shape parameters of &#934;, and the impact time). Define a residual "
"per star or per J_z-bin between the observed unwrapped &#952;<sub>z</sub> and the model prediction "
"&#952;<sub>0</sub> + &#957;<sub>z</sub>(J_z; p)&#183;T, and turn that into a likelihood.", B))

S.append(Paragraph("5.1 Point estimate: nonlinear least squares", styles["H2"]))
S.append(Paragraph(
"If you only want a best-fit point, minimize the sum of squared residuals with a gradient-based nonlinear "
"optimizer (Levenberg-Marquardt / L-BFGS via <code>scipy.optimize.least_squares</code> or "
"<code>minimize</code>). Fast, but gives no honest uncertainty on correlated parameters like "
"'&#961;<sub>DM</sub> vs. T' (more dark matter and a slightly different impact time can look similar in the "
"data &#8212; a classic degeneracy).", B))

S.append(Paragraph("5.2 Full posterior: MCMC / Hamiltonian Monte Carlo", styles["H2"]))
S.append(Paragraph(
"The standard approach in the actual literature is Bayesian: define a likelihood "
"L(p) = &#8719;<sub>stars</sub> P(data<sub>i</sub> | p) (or a Gaussian likelihood on the binned residuals), "
"combine with priors, and sample the posterior with an MCMC sampler:", B))
S.append(ListFlowable([
    ListItem(Paragraph("<b>emcee</b> &#8212; an affine-invariant ensemble sampler (many 'walkers' that propose "
                        "moves based on each other's positions); simple, derivative-free, widely used in "
                        "astrophysics.", B)),
    ListItem(Paragraph("<b>NUTS / Hamiltonian Monte Carlo</b> (via <code>numpyro</code>, <code>PyMC</code>, or "
                        "<code>Stan</code>) &#8212; uses the gradient of the log-posterior to propose much more "
                        "efficient moves in high dimensions; worth it once you have more than a handful of free "
                        "parameters, and natural if your potential model is implemented in a differentiable "
                        "framework (JAX) so autodiff gives you the gradients for free.", B)),
], bulletType="bullet", leftIndent=12))
S.append(pre(
"def log_likelihood(params, Jz, theta_unwrapped, sigma_theta):\n"
"    rho_dm, Sigma0, T = params\n"
"    pot = build_potential(rho_dm, Sigma0)\n"
"    nu_model = nu_z(Jz, pot)\n"
"    resid = theta_unwrapped - (theta0 + nu_model * T)\n"
"    return -0.5 * np.sum((resid / sigma_theta) ** 2)\n"
"\n"
"sampler = emcee.EnsembleSampler(nwalkers, ndim, log_likelihood,\n"
"                                 args=[Jz, theta_unwrapped, sigma_theta])\n"
"sampler.run_mcmc(p0, nsteps)\n"
"samples = sampler.get_chain(discard=burn_in, flat=True)   # posterior samples"
))
S.append(Paragraph(
"The output is not a single number but a posterior distribution over (&#961;<sub>DM</sub>, T, ...), from which "
"you report credible intervals and see directly which parameters are degenerate with each other (via the "
"posterior's covariance / corner plot).", B))

S.append(Paragraph("5.3 Validating the result", styles["H2"]))
S.append(ListFlowable([
    ListItem(Paragraph("<b>Bootstrap resampling</b>: resample stars with replacement, rerun the fit, and look "
                        "at the spread of recovered &#961;<sub>DM</sub> &#8212; a cheap, assumption-light way to "
                        "sanity-check the MCMC uncertainty.", B)),
    ListItem(Paragraph("<b>Cross-check against an independent method</b>: the local dynamical mass density can "
                        "also be estimated from the classical <b>Jeans equations</b> (hydrostatic-equilibrium-"
                        "like relations between the vertical density and velocity-dispersion profiles of a "
                        "tracer population) &#8212; agreement between the Jeans-based and spiral-based estimates "
                        "is a strong consistency check, since the two methods have very different systematics.", B)),
    ListItem(Paragraph("<b>Posterior predictive check</b>: simulate mock (z, v_z) data from the best-fit "
                        "potential and perturbation history, and verify it reproduces the observed residual map "
                        "(Figure 3) and unwound ridge (Figure 4) by eye and by summary statistic, not just the "
                        "single number you fitted.", B)),
], bulletType="bullet", leftIndent=12))

S.append(PageBreak())

# ---------------- 6. Summary table ----------------
S.append(Paragraph("6. Stage-by-stage summary", styles["H1"]))
data = [
    ["Stage", "Core algorithm", "Typical tool", "Rough cost"],
    ["Query & selection", "SQL predicate filtering (ADQL)", "astroquery / Gaia TAP", "O(N) index scan"],
    ["Astrometric solution\n(done by ESA, not you)", "Block-iterative sparse\nweighted least squares (AGIS)", "ESA pipeline", "~10^9 unknowns,\n~6-10 outer iters"],
    ["Doppler / radial velocity\n(done by ESA, not you)", "Cross-correlation /\nmatched filtering", "ESA RVS pipeline", "O(N_templates) per star"],
    ["Spherical -> Cartesian\n+ error propagation", "Nonlinear transform +\nJacobian covariance propagation", "astropy.coordinates", "O(N)"],
    ["Galactocentric transform", "Affine transform\n(rotate + translate + boost)", "astropy Galactocentric", "O(N)"],
    ["Action-angle computation", "Staeckel approx. (semi-analytic)\nor symplectic orbit integration", "galpy / AGAMA", "O(N) Staeckel;\nO(N . steps) if integrating"],
    ["Density / residual map", "Histogram + Gaussian blur\n(KDE), or normalizing flow", "numpy/scipy, or\nPyTorch / JAX flow", "O(N log N) FFT-blur;\nflow: O(N) x epochs"],
    ["Ridge extraction", "Per-bin mode finding +\n1D/2D phase unwrapping", "numpy.unwrap, custom", "O(N_bins)"],
    ["Parameter inference", "Nonlinear least squares, or\nMCMC / HMC", "scipy.optimize,\nemcee / numpyro", "opt: O(iters);\nMCMC: O(walkers x steps)"],
]
tbl = Table(data, colWidths=[3.6*cm, 4.6*cm, 3.6*cm, 3.6*cm])
tbl.setStyle(TableStyle([
    ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#2b5a8c")),
    ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
    ("FONTSIZE", (0, 0), (-1, -1), 7.6),
    ("GRID", (0, 0), (-1, -1), 0.5, colors.grey),
    ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
    ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, colors.HexColor("#f2f6fa")]),
    ("LEFTPADDING", (0, 0), (-1, -1), 4),
    ("RIGHTPADDING", (0, 0), (-1, -1), 4),
    ("TOPPADDING", (0, 0), (-1, -1), 4),
    ("BOTTOMPADDING", (0, 0), (-1, -1), 4),
]))
S.append(tbl)
S.append(Spacer(1, 16))

S.append(Paragraph("7. Further reading (the actual papers behind this pipeline)", styles["H1"]))
S.append(ListFlowable([
    ListItem(Paragraph("Antoja et al. 2018, <i>Nature</i> &#8212; the original discovery of the phase-space "
                        "spiral in Gaia DR2.", B)),
    ListItem(Paragraph("Binney & Sch&#246;nrich 2018, <i>MNRAS</i> &#8212; early analytic/toy modelling of the "
                        "winding mechanism.", B)),
    ListItem(Paragraph("Darling & Widrow 2019, <i>MNRAS</i> &#8212; one-dimensional pendulum / pure phase-mixing "
                        "toy models of the spiral.", B)),
    ListItem(Paragraph("Widmark, Laporte, et al. 2021-2022, <i>A&amp;A</i> ('Weighing the Galactic disk using "
                        "phase-space spirals I & II') &#8212; the unwinding / potential-fitting method described "
                        "in Section 4-5 here.", B)),
    ListItem(Paragraph("An, Naik, Evans & Burrage 2023-2024 &#8212; normalizing-flow density models of the full "
                        "6D Gaia distribution function, used to detect and characterize the spiral and other "
                        "substructure without binning.", B)),
    ListItem(Paragraph("Laporte et al. 2019 &#8212; N-body simulations of the Sagittarius dwarf's disk passages "
                        "as the likely perturber.", B)),
], bulletType="bullet", leftIndent=12))

S.append(Spacer(1, 10))
S.append(Paragraph("Prepared as background/methods reading for the project outlined in "
                    "milky_way_phase_space_spiral_project.md.", styles["Caption"]))

doc.build(S)
print("PDF written:", os.path.join(OUT, "Gaia_PhaseSpaceSpiral_DeepDive.pdf"))
