# What is KS space? A plain-language guide

KSROP works out where a satellite will be in the future. To do that
accurately, it does its calculations on a special map of the orbit called
**KS space**. This page explains the idea without any maths. The technical
details are in the [README](../README.md#9-method) and
[ALGORITHM.md](../ALGORITHM.md).

## Why ordinary maps make this hard

A satellite goes round the Earth on an oval path. The shape is simple; the
motion is not.

- It **speeds up** as it swings in close to the Earth and **slows down** far
  away. On a very stretched orbit it moves about twenty times faster at its
  closest point than at its farthest.
- The usual formulas contain a step that is like dividing by the satellite's
  distance from the Earth's centre. When that distance is small, the result
  is very large, and small rounding errors grow with it.

So a computer following the satellite must take very small steps near the
Earth, and its errors add up. The hardest cases are very stretched orbits and
old satellites spiralling down to burn up in the atmosphere. KSROP handles
both.

## The KS idea: a new clock and a new map

In 1965 two mathematicians, Paul Kustaanheimo and Eduard Stiefel, found a way
to look at the same orbit differently. They made two changes at once.

1. **A new clock.** Ordinary seconds are swapped for a clock that ticks slowly
   when the satellite is close to the Earth and quickly when it is far away.
   Measured with this clock, the satellite goes round at a much steadier pace.
2. **A new map.** The satellite's position is written with four numbers
   instead of the usual three. They are chosen so that the oval, with the
   Earth off to one side, turns into a smooth, regular swing with the Earth in
   the middle: the same motion as a weight bouncing on a spring.

That new map is **KS space**.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/ks_views_dark.svg">
  <img src="figures/ks_views_light.svg" width="880" alt="One stretched orbit drawn twice. Left: the ordinary map, an oval with the Earth near one end. Right: the KS map, an oval with the Earth at the centre. Top row: dots at equal ticks of ordinary seconds are bunched far from the Earth and spread out close to it. Bottom row: dots at equal ticks of the KS clock are spread much more evenly.">
</picture>

*Each orange dot marks one equal tick of a clock. Top row: ordinary seconds.
Bottom row: the KS clock. Left: the orbit as we normally draw it. Right: the
same orbit on the KS map.*

## How much steadier?

"Pace change" here means how many times faster the satellite moves at its
fastest moment than at its slowest, over one trip round the Earth.

| How stretched the orbit is | Example | Pace change, ordinary seconds | Pace change, KS clock |
|---|---|---|---|
| 0 | a circle | 1× | 1× |
| 0.3 | a mildly oval orbit | 1.9× | 1.05× |
| 0.7 | close to the Molniya orbits used by Russian communications satellites | 5.7× | 1.4× |
| 0.9 | a very elongated orbit | 19× | 2.3× |

## A comparison from everyday maps

Some world maps are drawn so that a ship steering a fixed compass course
moves along a straight line on the paper, even though its real path over the
globe is curved. KS does something similar for orbits: on its map, every orbit
becomes the simplest kind of motion there is, a regular swing.

## Why four numbers?

An ordinary position needs three numbers: left and right, forward and back, up
and down. The KS trick only works with one extra number. That fourth number is
like a spare dial: turning it changes the description, but not where the
satellite actually is.

The pictures on this page use a flat, two-number version of the trick, which
shows the same effect in miniature: two opposite points on the KS loop are one
and the same real position.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/ks_spare_dial_dark.svg">
  <img src="figures/ks_spare_dial_light.svg" width="640" alt="Left: the KS loop with two opposite points marked. Right: the real orbit, where both points lead to the same position.">
</picture>

## Why it helps

- A regular swing is easy to follow accurately, so errors grow slowly.
- The "dividing by a tiny distance" problem disappears.
- It works just as well for round orbits as for very stretched ones.
- Real-world effects show up as small nudges to a simple swing, which keeps
  them easy to handle. KSROP includes the Earth's uneven gravity, the pull of
  the Sun and Moon, air drag, and the push of sunlight.

## The catch

Answers have to be translated back into real positions and real time, and the
two clocks must never be mixed up. Comparing two satellites at the same KS
tick, instead of at the same real moment, is an easy and costly mistake.

## What KSROP does with it

KSROP follows a satellite through KS space step by step, adding the effects
listed above along the way (see [Features](../README.md#1-features)). Its
results are checked against independent orbit software, including NASA's GMAT.

## Try it yourself

[**Open the interactive version**](https://hari251086.github.io/KSROP/ks-space.html)
of the first picture in your web browser, then stretch the orbit with the
slider and switch between the two clocks. The page is
[`ks-space.html`](ks-space.html) in this folder; it also works offline if you
download it and open it directly.

## History and further reading

- Tullio Levi-Civita found the flat, two-number version in 1920 (*Acta
  Mathematica* 42, 99–144).
- Paul Kustaanheimo and Eduard Stiefel extended it to real, three-dimensional
  orbits in 1965 (*Journal für die reine und angewandte Mathematik* 218,
  204–219).
- E. L. Stiefel and G. Scheifele, *Linear and Regular Celestial Mechanics*
  (Springer, 1971), is the standard textbook.

The figures are drawn by [`figures/make_ks_figures.py`](figures/make_ks_figures.py),
which also prints the pace table above.
