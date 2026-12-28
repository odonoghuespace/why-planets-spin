# Why Planets Spin Anticlockwise

Why do most planets spin anticlockwise, seen from above the Sun's north pole? In four steps, a young planet sweeps up pebbles in a turning disk of gas and spins up from still.

**Live:** https://odonoghuespace.github.io/why-planets-spin/

## Steps

- **The disk:** a disk of gas and dust turns anticlockwise round a young star, so everything in it orbits that way. Each orbit, a line of dust is laid out from the star and winds into a spiral, because inner orbits are faster.
- **Pebbles in gas:** zoomed in on a young planet, riding along with its orbit (the star is to the left). Dust inside the orbit overtakes the planet and dust outside falls behind. Gas slows the pebbles, so they sink in gently and swirl onto the planet anticlockwise. A track that hits the planet turns blue if it spins the planet anticlockwise and red if clockwise, and is thicker for a bigger twist. The planet starts still and spins up anticlockwise. The read-out gives the planet's day length, assuming it is as dense as Earth, and a small view shows where the planet is in the disk.
- **No gas:** the same planet without gas. More rocks clip it the wrong way round, so it spins up clockwise.
- **The planets today:** the eight planets with their true axial tilts and spin directions. Six spin anticlockwise, Venus spins backwards and Uranus lies on its side.

Speed runs from ¼× to 4×. Scroll or pinch to zoom the riding-along view; double-click resets it. **← →** or **1–4** change step, **R** restarts the step, space pauses and **H** hides the controls.

## Method

- **Equations:** Hill's equations, in a small frame that orbits with the planet. Units are the orbital rate Ω and the Hill radius, the distance within which the planet's gravity beats the star's tide.
- **Forces:** debris feels the star's tide, the Coriolis effect and the planet's gravity. With gas on, it is also dragged towards the local Keplerian flow of the gas.
- **Gas drag:** the stopping time is 0.3/Ω. That is roughly a half-metre stone near Earth's orbit, or a smaller pebble further out, where the gas is thinner.
- **Simplifications:** debris starts on circular orbits in a flat disk. Debris doesn't pull on other debris, and the planet doesn't disturb the gas.
- **Integration:** fourth-order Runge–Kutta, with steps that shrink near the planet.
- **The planet:** its radius is 0.1 Hill radii (Earth's is about 0.004). It starts still, with the mass of 100 impacts. Each impact adds its mass and its angular momentum about the planet, measured against the stars: *h* = *x v<sub>y</sub>* − *y v<sub>x</sub>* + Ω*r*².
- **Growth:** the planet grows at fixed density, so its radius stays the same share of its Hill radius. An impact at mass *M* brings *h M*<sup>2/3</sup>. The spin is the total angular momentum divided by 0.4 *M R*².
- **Day length:** the spin as a share of break-up speed, converted for Earth's mean density of 5.51 g/cm³. At that density a planet spinning at break-up turns once every 1.41 hours.
- **Results with these settings** (about 5,000 impacts per run, three runs):
  - Pebbles in gas end at about 26% of break-up speed, anticlockwise: a day of about 5½ hours. 59–61% of impacts spin the planet anticlockwise, and each of those brings about twice the twist of the others.
  - Without gas, the planet ends at about 30% of break-up speed, clockwise. About 65% of impacts spin it clockwise.
- **Step 1 is a sketch:** orbits are circular, and the planet's neighbourhood is drawn far larger than it really is.
- **Axial tilts** (obliquity to the orbit) come from the NASA Planetary Fact Sheets. Arrows point along each planet's spin axis (its angular momentum), so each planet turns anticlockwise seen from its arrow tip. All planets are drawn the same size and turning at the same rate. [Planet Tilts and Spins](https://odonoghuespace.github.io/planet-tilts-and-spins/) shows their true rotation periods.

## Further reading

- Lissauer & Kary 1991, *Icarus* 94, 126: the origin of the systematic component of planetary rotation.
- Dones & Tremaine 1993, *Icarus* 103, 67: on the origin of planetary spins.
- Johansen & Lacerda 2010, *MNRAS* 404, 475: prograde rotation of protoplanets by accretion of pebbles in a gaseous environment.
- Kokubo & Genda 2010, *ApJ* 714, L21: terrestrial planets formed by giant impacts end up with spin axes pointing in random directions.
- Visser, Ormel, Dominik & Ida 2020, *Icarus*: spinning up planetary bodies by pebble accretion ([arXiv:1907.04368](https://arxiv.org/abs/1907.04368)).

## Licence

MIT (see `LICENSE`).
