import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import os

OUT = os.path.dirname(os.path.abspath(__file__))
FIGDIR = os.path.join(OUT, "figs")
os.makedirs(FIGDIR, exist_ok=True)

plt.rcParams.update({"font.size": 11, "axes.titlesize": 13})

# ---------- Figure 1: Parallax geometry ----------
fig, ax = plt.subplots(figsize=(6, 4.2))
sun = np.array([0, 0])
star = np.array([5.5, 0.3])
e1 = np.array([-1.2, 0.0])   # Earth position, January
e2 = np.array([1.2, 0.0])    # Earth position, July
ax.scatter(*sun, color="gold", s=200, zorder=5, edgecolor="k")
ax.text(0, -0.35, "Sun", ha="center")
ax.scatter(*e1, color="tab:blue", s=60, zorder=5)
ax.text(e1[0], e1[1]+0.15, "Earth\n(Jan)", ha="center", fontsize=9)
ax.scatter(*e2, color="tab:blue", s=60, zorder=5)
ax.text(e2[0], e2[1]+0.15, "Earth\n(Jul)", ha="center", fontsize=9)
ax.scatter(*star, color="white", s=120, zorder=5, edgecolor="k", marker="*")
ax.text(star[0]+0.15, star[1], "Nearby star", va="center")
# orbit circle
theta = np.linspace(0, 2*np.pi, 200)
ax.plot(1.2*np.cos(theta), 1.2*np.sin(theta)*0.25, color="tab:blue", lw=1, alpha=0.4)
# sight lines to star
for e, lbl in [(e1, "Jan"), (e2, "Jul")]:
    ax.plot([e[0], star[0]], [e[1], star[1]], color="gray", lw=1, ls="--")
# far background reference (distant quasars) - a vertical line far right
ax.axvline(7.2, color="lightgray", lw=10, zorder=0)
ax.text(7.2, -0.35, "distant background\n(fixed quasars)", ha="center", fontsize=8, color="gray")
# parallax angle annotation
ax.annotate("", xy=(star[0]-0.6, star[1]+0.55), xytext=(star[0]-0.6, star[1]-0.1),
            arrowprops=dict(arrowstyle="<->", color="tab:red"))
ax.text(star[0]-1.1, star[1]+0.25, r"apparent shift$\propto \varpi$", color="tab:red", fontsize=9)
ax.set_xlim(-2, 8)
ax.set_ylim(-1, 1.3)
ax.axis("off")
ax.set_title("Parallax: Gaia measures the tiny apparent wobble\nof a star against the far background as Earth orbits the Sun")
fig.tight_layout()
fig.savefig(os.path.join(FIGDIR, "parallax.png"), dpi=170)
plt.close(fig)

# ---------- Figure 2: Proper motion ----------
fig, ax = plt.subplots(figsize=(6, 4.2))
np.random.seed(3)
bg = np.random.uniform(-3, 3, size=(40, 2))
ax.scatter(bg[:,0], bg[:,1], s=8, color="lightgray")
t = np.linspace(0, 1, 6)
path = np.stack([-2 + 3.2*t, -1 + 1.8*t + 0.15*np.sin(4*t)], axis=1)
ax.plot(path[:,0], path[:,1], color="tab:red", lw=1.5, zorder=4)
for i, p in enumerate(path):
    ax.scatter(*p, color="tab:red", s=40-4*i, zorder=5)
ax.text(path[0,0]-0.1, path[0,1]-0.3, "epoch 1\n(~2014)", ha="center", fontsize=8)
ax.text(path[-1,0]+0.1, path[-1,1]+0.25, "epoch N\n(~2026+)", ha="center", fontsize=8)
ax.annotate(r"proper motion $\mu_\alpha,\mu_\delta$", xy=path[-1], xytext=(path[-1,0]-1.3, path[-1,1]-1.2),
            arrowprops=dict(arrowstyle="->", color="tab:red"))
ax.set_xlim(-3, 3); ax.set_ylim(-3, 3)
ax.axis("off")
ax.set_title("Proper motion: a star's slow angular creep across the sky,\nmeasured against the fixed quasar reference frame over many epochs")
fig.tight_layout()
fig.savefig(os.path.join(FIGDIR, "propermotion.png"), dpi=170)
plt.close(fig)

# ---------- Figure 3: Galactocentric cylindrical coordinates ----------
fig = plt.figure(figsize=(6.4, 4.6))
ax = fig.add_subplot(111, projection="3d")
th = np.linspace(0, 2*np.pi, 100)
for rr in [3, 5, 8]:
    ax.plot(rr*np.cos(th), rr*np.sin(th), 0, color="gray", lw=0.6, alpha=0.6)
ax.scatter(0, 0, 0, color="orange", s=120, label="Galactic Center")
sun_R, sun_phi = 8.1, 0.0
ax.scatter(sun_R, sun_phi, 0.02, color="gold", edgecolor="k", s=80, label="Sun")
star_R, star_phi, star_z = 8.3, 0.35, 0.3
ax.scatter(star_R*np.cos(star_phi), star_R*np.sin(star_phi), star_z, color="tab:red", s=60, label="local star")
ax.plot([0, star_R*np.cos(star_phi)], [0, star_R*np.sin(star_phi)], [0,0], color="tab:red", lw=1, ls="--")
ax.plot([star_R*np.cos(star_phi), star_R*np.cos(star_phi)], [star_R*np.sin(star_phi), star_R*np.sin(star_phi)], [0, star_z], color="tab:red", lw=1, ls="--")
ax.text(star_R*np.cos(star_phi), star_R*np.sin(star_phi), star_z+0.15, "(R, phi, z)", fontsize=9)
ax.set_xlabel("x [kpc]"); ax.set_ylabel("y [kpc]"); ax.set_zlabel("z [kpc]")
ax.legend(loc="upper left", fontsize=8)
ax.set_title("Galactocentric cylindrical coordinates:\nR (radius), phi (azimuth), z (height above the midplane)")
ax.view_init(elev=22, azim=-60)
fig.tight_layout()
fig.savefig(os.path.join(FIGDIR, "coords.png"), dpi=170)
plt.close(fig)

# ---------- Figure 4: Phase-space spiral toy simulation ----------
rng = np.random.default_rng(0)
N = 6000
# background (unperturbed) population: smooth ellipse in (z, vz), smaller amplitude many ages
z0 = rng.normal(0, 0.25, N)
vz0 = rng.normal(0, 18, N)

# perturbed clump: stars with a spread of oscillation amplitudes/energies,
# frequency decreases with amplitude (anharmonic potential) -> differential winding
M = 4000
amp = np.abs(rng.normal(0.35, 0.12, M))       # vertical action-like amplitude
phase0 = rng.uniform(0, 2*np.pi, M)
nu0 = 70.0                                     # base frequency (km/s/kpc-ish units, illustrative)
nu = nu0 * (1.0 - 0.9*amp)                      # anharmonic: bigger amplitude -> slower
t_since_kick = 1.0                              # illustrative "time units" elapsed
phase = phase0 + nu * t_since_kick
z_p = amp * np.cos(phase) * 1.0
vz_p = amp * np.sin(phase) * 45.0

fig, axes = plt.subplots(1, 2, figsize=(9.5, 4.3))
axes[0].scatter(z0, vz0, s=1, color="lightgray")
axes[0].scatter(z_p, vz_p, s=1, color="lightgray")
axes[0].set_title("Raw (z, $v_z$) scatter:\nspiral hidden under the smooth background")
axes[0].set_xlabel("z [kpc]"); axes[0].set_ylabel(r"$v_z$ [km/s]")

# density residual via 2D histogram vs smoothed version
allz = np.concatenate([z0, z_p]); allvz = np.concatenate([vz0, vz_p])
bins = 70
H, xedges, yedges = np.histogram2d(allz, allvz, bins=bins, range=[[-1.2,1.2],[-70,70]])
def box_blur(img, radius=4, passes=3):
    out = img.copy()
    for _ in range(passes):
        k = 2*radius+1
        padded = np.pad(out, radius, mode="edge")
        csum = np.cumsum(np.cumsum(padded, axis=0), axis=1)
        csum = np.pad(csum, ((1,0),(1,0)), mode="constant")
        H_, W_ = out.shape
        total = (csum[k:k+H_, k:k+W_] - csum[0:H_, k:k+W_]
                 - csum[k:k+H_, 0:W_] + csum[0:H_, 0:W_])
        out = total / (k*k)
    return out

H0 = box_blur(H, radius=5, passes=3)
with np.errstate(divide="ignore", invalid="ignore"):
    resid = (H - H0) / np.where(H0>0, H0, np.nan)
im = axes[1].imshow(resid.T, origin="lower", extent=[-1.2,1.2,-70,70], aspect="auto",
                     cmap="RdBu_r", vmin=-1, vmax=1)
axes[1].set_title(r"Density residual $\Delta\rho=(\rho-\rho_0)/\rho_0$:\nthe winding spiral emerges")
axes[1].set_xlabel("z [kpc]"); axes[1].set_ylabel(r"$v_z$ [km/s]")
fig.colorbar(im, ax=axes[1], shrink=0.8, label=r"$\Delta\rho$")
fig.tight_layout()
fig.savefig(os.path.join(FIGDIR, "spiral.png"), dpi=170)
plt.close(fig)

print("Figures written to", FIGDIR)

# ================= Build PDF =================
from reportlab.lib.pagesizes import A4
from reportlab.lib.units import cm
from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
from reportlab.lib.enums import TA_CENTER
from reportlab.platypus import (SimpleDocTemplate, Paragraph, Spacer, Image,
                                 PageBreak, Table, TableStyle, ListFlowable, ListItem)
from reportlab.lib import colors

styles = getSampleStyleSheet()
styles.add(ParagraphStyle(name="Center", parent=styles["Normal"], alignment=TA_CENTER))
styles.add(ParagraphStyle(name="Caption", parent=styles["Normal"], fontSize=9,
                           textColor=colors.gray, alignment=TA_CENTER, spaceAfter=10))
styles.add(ParagraphStyle(name="H1", parent=styles["Heading1"], spaceBefore=18, spaceAfter=8))
styles.add(ParagraphStyle(name="H2", parent=styles["Heading2"], spaceBefore=12, spaceAfter=6))
styles.add(ParagraphStyle(name="Body", parent=styles["Normal"], fontSize=10.3, leading=15, spaceAfter=8))
styles.add(ParagraphStyle(name="Mono", parent=styles["Code"], fontSize=8.6, leading=11,
                           backColor=colors.whitesmoke, borderPadding=6))

doc = SimpleDocTemplate(os.path.join(OUT, "Gaia_PhaseSpaceSpiral_Background.pdf"),
                         pagesize=A4, topMargin=1.6*cm, bottomMargin=1.6*cm,
                         leftMargin=1.9*cm, rightMargin=1.9*cm)

S = []
B = styles["Body"]

S.append(Paragraph("How Gaia Measures the Galaxy, and How We Find the Phase-Space Spiral", styles["Title"]))
S.append(Paragraph("Background notes for the Milky Way phase-space spiral / Gaia DR4 project", styles["Center"]))
S.append(Spacer(1, 16))

S.append(Paragraph("1. What Gaia actually measures", styles["H1"]))
S.append(Paragraph(
"Gaia is a satellite at the Sun-Earth L2 point that has been continuously scanning the whole sky since 2014, "
"re-observing roughly two billion stars dozens to hundreds of times each over its mission. It measures three "
"independent physical quantities per star, and these three are exactly what you need to reconstruct a 3D "
"position and 3D velocity.", B))

S.append(Paragraph("1.1 Parallax &#8594; distance", styles["H2"]))
S.append(Paragraph(
"As the Earth (and Gaia with it) orbits the Sun, nearby stars appear to wobble very slightly back and forth "
"against the essentially fixed background of extremely distant quasars. The amplitude of that wobble, the "
"parallax angle &#x3d6; (varpi), is inversely proportional to distance: d [pc] = 1 / &#x3d6; [arcsec]. Gaia measures "
"&#x3d6; astrometrically by fitting the star's repeated sky positions over the mission baseline to a 1-AU-amplitude "
"sinusoid. For DR3 the best-measured stars have parallax precision around 20-40 microarcseconds; DR4 (using "
"the full ~66-month, soon 10.5-year baseline) roughly halves these uncertainties.", B))
S.append(Image(os.path.join(FIGDIR, "parallax.png"), width=14*cm, height=14*cm*4.2/6))
S.append(Paragraph("Figure 1: Parallax geometry. The star's apparent position shifts slightly over the year "
                    "relative to the far background; the size of that shift gives the distance.", styles["Caption"]))

S.append(Paragraph("1.2 Proper motion &#8594; tangential velocity", styles["H2"]))
S.append(Paragraph(
"Besides the periodic parallax wobble, most stars also have a genuine, essentially linear drift across the "
"sky, the proper motion (&#956;&#945;*, &#956;&#948;), in milliarcseconds per year. This comes from the star's real "
"transverse velocity through space combined with its distance: a star twice as far away needs twice the "
"physical speed to produce the same angular drift. Combined with the parallax distance, proper motion converts "
"directly into a tangential velocity in km/s.", B))
S.append(Image(os.path.join(FIGDIR, "propermotion.png"), width=14*cm, height=14*cm*4.2/6))
S.append(Paragraph("Figure 2: Proper motion is the star's slow angular creep across the sky over the "
                    "mission's many epochs, measured relative to distant quasars that define an essentially "
                    "non-rotating reference frame.", styles["Caption"]))

S.append(Paragraph("1.3 Radial velocity &#8594; line-of-sight velocity", styles["H2"]))
S.append(Paragraph(
"Astrometry alone (parallax + proper motion) gives distance and the two sky-plane velocity components, but "
"not motion along the line of sight. For that, Gaia's onboard Radial Velocity Spectrometer (RVS) takes "
"medium-resolution spectra around the Calcium triplet (~845-872 nm) and measures the Doppler shift of those "
"absorption lines: v_los = c * (&#916;&#955; / &#955;). This is the same physics as the Doppler shift you know from "
"introductory mechanics/optics, just applied to stellar absorption lines instead of sound or a rotating source. "
"RVS only works for brighter stars (historically G &lt; ~14-16 mag), which is precisely why the project's ADQL "
"query must require radial_velocity IS NOT NULL - it silently restricts the sample to the subset of stars "
"bright enough for a spectroscopic velocity.", B))

S.append(Paragraph("1.4 Putting it together: the 6D phase-space vector", styles["H2"]))
S.append(Paragraph(
"For every star that has all three measurements (parallax, proper motion, radial velocity), you can assemble "
"a complete 6D state: 3 position coordinates (RA, Dec, distance) and 3 velocity components (two tangential "
"from proper motion + distance, one radial from the Doppler shift). This full 6D vector per star is exactly "
"the 'complete phase-space vector' the project document refers to, and it is the only way to study dynamics "
"(as opposed to just the static density of stars on the sky).", B))

S.append(PageBreak())

S.append(Paragraph("2. From the sky to galactocentric coordinates", styles["H1"]))
S.append(Paragraph(
"Gaia's raw outputs (RA, Dec, parallax, proper motions, radial velocity) live in a coordinate frame centered "
"on the Sun/Gaia, in spherical equatorial coordinates. For galactic dynamics you want a frame centered on the "
"Galaxy itself, and ideally one whose symmetry matches the disk: galactocentric cylindrical coordinates "
"(R, &#966;, z) for position and (v_R, v_&#966;, v_z) for velocity.", B))
S.append(Image(os.path.join(FIGDIR, "coords.png"), width=12.5*cm, height=12.5*cm*4.6/6.4))
S.append(Paragraph("Figure 3: Galactocentric cylindrical coordinates. R is the distance from the Galactic "
                    "rotation axis, phi is the azimuthal angle around it, and z is height above the disk "
                    "midplane - the quantity whose oscillation produces the phase-space spiral.", styles["Caption"]))
S.append(Paragraph(
"astropy.coordinates performs this transform in two stages: (1) convert ICRS sky coordinates + distance + "
"proper motion + radial velocity into a Cartesian frame centered on the Sun (Galactic Cartesian x, y, z and "
"velocities); (2) shift and rotate into the Galactocentric frame, which requires knowing - and therefore "
"assuming - the Sun's distance from the Galactic Center (~8.1-8.2 kpc), its height above the midplane "
"(~20-25 pc), and its full velocity relative to the Galactic Center (the Sun's own orbital motion plus its "
"'peculiar velocity' relative to local average disk stars). These Solar-position/velocity parameters are "
"themselves measured quantities with real uncertainties, and they propagate directly into any (z, v_z) "
"analysis - worth flagging explicitly in a methods section.", B))

S.append(Paragraph("3. What the ADQL query is actually selecting, and why", styles["H1"]))
S.append(Paragraph(
"The sample definition is not a formality - every cut shapes what you can and cannot see in the spiral:", B))
S.append(ListFlowable([
    ListItem(Paragraph("<b>distance_gspphot &lt; 500 pc</b> (or a parallax-based cut): restricts to the 'solar "
                        "neighborhood.' This matters because the spiral is a local phenomenon (a fossil of a "
                        "perturbation we happen to sit inside); it also keeps parallax fractional errors small, "
                        "since errors grow faster than linearly with distance for a fixed angular precision.", B)),
    ListItem(Paragraph("<b>radial_velocity IS NOT NULL</b>: without this you only have 5D (missing line-of-sight "
                        "velocity), which is not enough to compute v_z accurately off-plane; this is the single "
                        "biggest sample-size bottleneck (RVS-selected stars are a small, brighter-biased subset "
                        "of all astrometric sources).", B)),
    ListItem(Paragraph("<b>phot_g_mean_mag, bp_rp</b> (color/magnitude): used later to split the sample into "
                        "young/metal-rich vs. old/metal-poor populations (Phase 4), and to apply quality/quasar-"
                        "contamination cuts.", B)),
    ListItem(Paragraph("Typical additional quality cuts not yet in the snippet but standard practice: "
                        "<i>parallax_over_error &gt; some threshold</i> (reject noisy parallaxes), "
                        "<i>ruwe &lt; 1.4</i> (reject astrometric solutions with bad fits, e.g. unresolved "
                        "binaries), and a radial_velocity_error cut.", B)),
], bulletType="bullet", leftIndent=12))

S.append(PageBreak())

S.append(Paragraph("4. What the spiral actually looks like, and why we must subtract the background", styles["H1"]))
S.append(Paragraph(
"A toy simulation illustrates the core idea. Left: a population of stars given a coherent vertical 'kick' "
"(e.g. by a passing dwarf galaxy), sitting on top of the much larger unperturbed background population, "
"plotted directly in (z, v_z). The spiral is invisible - it is a small-contrast feature buried in a dominant "
"smooth blob. Right: after estimating a smooth reference density &#961;&#8320;(z, v_z) (here via heavy Gaussian "
"smoothing of the same data) and computing the relative residual &#916;&#961; = (&#961;-&#961;&#8320;)/&#961;&#8320;, the winding "
"spiral arms appear clearly as alternating over/under-densities.", B))
S.append(Image(os.path.join(FIGDIR, "spiral.png"), width=16*cm, height=16*cm*4.3/9.5))
S.append(Paragraph("Figure 4: Toy simulation (not real data) illustrating why residual-density mapping, not a "
                    "raw scatter plot, is what reveals the phase-space spiral.", styles["Caption"]))

S.append(Paragraph("4.1 Why it winds: differential phase mixing", styles["H2"]))
S.append(Paragraph(
"Each star oscillates vertically through the disk plane at a frequency &#957;_z that depends on its oscillation "
"amplitude, because the real vertical potential is anharmonic (steeper close to the plane, flatter far from "
"it - unlike an ideal harmonic spring with constant frequency). Right after a perturbation, the kicked stars "
"are a localized clump in (z, v_z). Because &#957;_z differs star to star, the clump shears: fast oscillators lap "
"slow ones, and the clump winds into a spiral whose number of turns increases with elapsed time since the "
"perturbation. This is the galactic-dynamics analogue of phase mixing in any Vlasov/collisionless kinetic "
"system - the same mathematics that appears in plasma physics.", B))

S.append(Paragraph("4.2 Why it matters for dark matter", styles["H2"]))
S.append(Paragraph(
"The winding rate and detailed shape of the spiral depend on &#957;_z(z, E), which is set entirely by the total "
"mass distribution (stars + gas + dark matter) via Poisson's equation &#8711;&#178;&#934; = 4&#960;G&#961;_total. "
"Independently pin down the perturbation's timing (e.g. from the Sagittarius dwarf's orbital history), and the "
"observed spiral becomes a direct dynamical measurement of the local dark matter density and its vertical "
"profile - a way to 'weigh' invisible mass using only the motions of visible stars.", B))

S.append(Paragraph("5. Why Gaia DR4 specifically", styles["H1"]))
S.append(Paragraph(
"DR4 is expected to roughly double the time baseline used for astrometric fitting relative to DR3, which "
"improves parallax and proper motion precision by roughly a factor of ~2-3 for the astrometric solution, and - "
"critically for this project - is expected to substantially increase the number of stars with a measured "
"radial velocity (deeper RVS processing, including fainter stars than DR3's RVS limit). A larger, more precise "
"6D sample means a cleaner, less noise-dominated spiral signal, finer radial/azimuthal binning (enabling the "
"'azimuthal variation' extension), and better separation of stellar sub-populations by age/metallicity.", B))

S.append(Spacer(1, 10))
S.append(Paragraph("Prepared as background reading for the project outlined in "
                    "milky_way_phase_space_spiral_project.md.", styles["Caption"]))

doc.build(S)
print("PDF written:", os.path.join(OUT, "Gaia_PhaseSpaceSpiral_Background.pdf"))
