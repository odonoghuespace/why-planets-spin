# Why Planets Spin Anticlockwise

Why do most planets spin anticlockwise, seen from above the Sun's north pole? The app has three steps: the turning disk the planets grew in, a young planet spinning up from still as dust hits it at an angle, and the planets as they spin today.

**Live:** https://odonoghuespace.github.io/why-planets-spin/

## Steps

- **The disk:** a disk of dust turns anticlockwise round a young star, so everything in it orbits that way. Each orbit, a line of dust is laid out from the star and winds into a spiral, because inner orbits are faster.
- **A planet grows:** zoomed in on a young planet, riding along with its orbit (the star is to the left). Dust inside the orbit overtakes the planet and dust outside falls behind. Close in, the dust swirls round and hits the planet at an angle. A head-on hit adds mass but no spin; a slanting hit also gives a twist. A track that hits the planet turns blue if it pushes the planet anticlockwise and red if clockwise, and is thicker for a bigger twist. The planet starts still and spins up anticlockwise.
  - *How the dust hits:* a fan showing the directions hits arrive from, over a close-up of the planet's surface. Head-on is at the top and glancing at the sides. The panel gives each kind of hit's share and average angle.
  - *How fast it spins:* the planet's spin after each impact, and the length of day it gives.
  - The read-out gives the planet's day length, assuming it is as dense as Earth. A small view shows where the planet is in the disk.
- **The planets today:** the eight planets with their true axial tilts and spin directions. Six spin anticlockwise, Venus spins backwards and Uranus lies on its side.

On phones the captions are shorter, the controls fit on one row, and the riding-along view and the fan have fewer labels.

Speed runs from ¼× to 8×. Scroll or pinch to zoom the riding-along view; double-click resets it. Hover over or tap a chart to read its numbers. **← →** or **1–3** change step, **R** restarts the step, space pauses and **H** hides the controls.

## Method

- **Equations:** Hill's equations, in a small frame that orbits with the planet. Units are the orbital rate Ω and the Hill radius, the distance within which the planet's gravity beats the star's tide.
- **Forces:** the dust feels the star's tide, the Coriolis effect, the planet's gravity and drag from the disk's gas. The gas flows at the local Keplerian speed.
- **Gas drag:** the stopping time is 0.3/Ω, roughly a half-metre stone near Earth's orbit, or a smaller pebble further out, where the gas is thinner.
  - The drag lets the dust drift in slowly, and the Coriolis effect then swirls it onto the planet anticlockwise.
  - Without gas, the same rocks spin the planet clockwise: about 30% of break-up speed, with about 65% of impacts clockwise (compare Lissauer & Kary 1991).
  - So the gas is what makes the difference. The app keeps it in the background.
- **Simplifications:** dust starts on circular orbits in a flat disk. Dust doesn't pull on other dust, and the planet doesn't disturb the gas.
- **Integration:** fourth-order Runge–Kutta, with steps that shrink near the planet.
- **The planet:** its radius is 0.1 Hill radii (Earth's is about 0.004). It starts still, with the mass of 100 impacts. Each impact adds its mass and its angular momentum about the planet, measured against the stars: *h* = *x v<sub>y</sub>* − *y v<sub>x</sub>* + Ω*r*².
- **Growth:** the planet grows at fixed density, so its radius stays the same share of its Hill radius. An impact at mass *M* brings *h M*<sup>2/3</sup>. The spin is the total angular momentum divided by 0.4 *M R*².
- **Angle of a hit:** measured from straight down onto the surface (head-on, 0°) to skimming it (90°). It uses the dust's velocity relative to the planet, measured against the stars, so its side always matches the twist.
  - The twist is *R* × speed × sin(angle).
  - Hits land at close to the planet's escape speed, so the angle sets the twist.
  - Each wedge of the fan covers 5°, with its area in proportion to its number of hits.
- **Day length:** the spin as a share of break-up speed, converted for Earth's mean density of 5.51 g/cm³. At that density a planet spinning at break-up turns once every 1.41 hours.
- **Results with these settings** (about 4,900 impacts per run, three runs):
  - The spin ends at about 26% of break-up speed, anticlockwise: a day of about 5½ hours.
  - 58–60% of impacts push the planet anticlockwise.
  - Anticlockwise hits arrive about 22° from head-on on average, against about 10° for clockwise ones, so each brings about twice the twist.
  - Almost every hit lands within 40° of head-on.
- **Step 1 is a sketch:** orbits are circular, and the planet's neighbourhood is drawn far larger than it really is.
- **Axial tilts** (obliquity to the orbit) come from the NASA Planetary Fact Sheets.
  - Arrows point along each planet's spin axis (its angular momentum), so each planet turns anticlockwise seen from its arrow tip.
  - All planets are drawn the same size and turning at the same rate.
  - [Planet Tilts and Spins](https://odonoghuespace.github.io/planet-tilts-and-spins/) shows their true rotation periods.

## Further reading

- Lissauer & Kary 1991, *Icarus* 94, 126: the origin of the systematic component of planetary rotation.
- Dones & Tremaine 1993, *Icarus* 103, 67: on the origin of planetary spins.
- Johansen & Lacerda 2010, *MNRAS* 404, 475: prograde rotation of protoplanets by accretion of pebbles in a gaseous environment.
- Kokubo & Genda 2010, *ApJ* 714, L21: terrestrial planets formed by giant impacts end up with spin axes pointing in random directions.
- Visser, Ormel, Dominik & Ida 2020, *Icarus*: spinning up planetary bodies by pebble accretion ([arXiv:1907.04368](https://arxiv.org/abs/1907.04368)).

## Licence

MIT (see `LICENSE`).
