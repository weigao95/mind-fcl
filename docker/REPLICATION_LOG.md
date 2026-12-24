---
venue: IROS
year: 2024
repo: weigao95__mind-fcl
url: https://github.com/weigao95/mind-fcl
commit: 3baafb1
paper: Efficient Incremental Penetration Depth Estimation between Convex Geometries
languages: C++
ros: none
upstream_docker: none
replication_files: Dockerfile, docker/pd_benchmark.cpp, docker/mpr_variant.cpp, docker/mpr_variant.h, docker/upstream_epa.cpp, docker/upstream_epa.h, docker/fcl_original.cpp, docker/exact_depth.py, docker/run_demo.py, docker/run_tests.sh, docker/CMakeLists.txt
base_image: ubuntu:22.04
gpu_required: "no"
data: "synthetic, as in the paper (random poses of spheres, capsules and sphere polyhedra); own random polytopes and boxes for the exact check"
demo: Tables I-III, the EPA figure and the shortcut ablation with 10000 poses per cell, then a check against exact depths from convex hulls
run_command: "docker build -t osrr/weigao95__mind-fcl:demo . && docker run --rm osrr/weigao95__mind-fcl:demo"
result: partial
result_detail: "FAIL on 2 of 7 criteria set before the runs; benchmark rewritten from the paper (not published). Depth error 0.96-1.32 um (paper 0.91-1.31), 1.7-3.1 us per query (paper 1.6-2.4), 20-93 times faster than libccd 2.1 (paper 20-45) and 20-54 times faster than FCL's corrected EPA; polyhedra 5.1-15 times (paper 6-10); shortcut saves 2.2-2.35x support calls and 2.0-2.4x time (paper about 2x and 2-3x); 0 failures in 660000 runs. Failed: direction error sphere-sphere at 25 deg 3.3 mrad (paper 1.38, limit 2x; the other 8 cells pass), and 251 of 255 unit tests pass (4 failures are contacts within 1 um). Beyond the paper: with a guess 45 deg off, 12-25 % of the runs with two polytopes end in a local optimum. DEEP baseline not released, not compared"
fixes: "none needed in the library; own benchmark; ctest must run in build/test (in build/ it finds no tests and returns 0); stock libccd 2.1 returns a wrong depth in 5-6 % of the runs, so its tolerance was calibrated on the median error and FCL's corrected EPA was added as a second baseline"
image_size: 1.31 GB
build_minutes: 22
work_minutes: 70
date: "2026-12-24"
---

## Summary

mind-fcl is a fork of FCL that contains the method of the paper: `MPR::IncrementalMinimumPenetrationDistance`, which refines a guess of
the penetration direction by sequential quadratic programming with a shortened Minkowski Portal Refinement (MPR). The library builds
unchanged on Ubuntu 22.04. The scripts behind the paper's tables are not in the repository, so the experiments were rewritten from the
paper and call the authors' functions. Depth error, run time, speed-up over EPA and the effect of the shortcut agree with the paper. One
of nine direction errors is outside the limit set before the runs, and four of the authors' unit tests fail on grazing contacts, so the
overall criterion is FAIL and the result is partial.

## Repository

- `include/fcl/cvx_collide/mpr_incremental_penetration.hpp`: the method (Algorithms 3 to 5 of the paper); new GJK and EPA beside it.
- `test/`: 65 gtest programs with 255 tests. `test/cvx_collide/mpr_refine_benchmark.cpp` times the method against the EPA of the old FCL for
  one guess angle (30 deg) and prints no errors; no program makes the tables. One branch, one commit, no issues.
- Not published: the benchmark scripts, the supplemental document that the paper refers to, the DEEP baseline, the version without shortcut,
  and the meshes for four private tests. Five more test sources are commented out in `test/CMakeLists.txt`.

## Steps

1. Read arXiv v2 (the IROS version) and v1, tables also from the source and the figures. v1 names the authors' CPU (AMD 3970X).
2. Wrote the criterion before the first build:
   - C1 mean depth error at most 2x the paper in each of the 9 cells of Table I;
   - C2 the same for the direction error of Table II;
   - C3 status OK in at least 99.9 % of the runs;
   - C4 speed ratio libccd/ours at least half of the paper's in each cell of Table III;
   - C5 polyhedra: ratio at least 3 at every vertex count (paper 6-10);
   - C6 support calls and time without/with shortcut at least 1.5 (paper about 2.1 and 2-3);
   - C7 all of the authors' unit tests pass.
3. Choices where the paper is silent: sphere radius 0.5 m; capsule radius 0.5 m, length 1 m (proportions of the authors' tests); poses uniform
   in +-1 m, kept if they collide; `MPR(1000, 1e-6)` in double precision, as in the authors' tests. Polyhedra are made by the authors'
   `makeSphereConvexUV(r, n, n)`; n = 6 to 50 gives 32 to 2452 vertices, which matches the range of the figures.
4. libccd calibration, before any run of the method: Ubuntu's libccd 2.1 (`ccdGJKPenetration`) returns a wrong depth, always too small and
   often 0, in 5-6 % of the runs at every tolerance (mean error 7-15 mm). Its `epa_tolerance` is also compared with a squared length.
   **Change to the written plan, made at this point:** the tolerance is the loosest power of ten with a *median* error under 2 um (1e-11)
   instead of the mean; C1 to C7 stayed as they were. FCL 0.7 contains a corrected copy of this EPA (`libccd_extension::ccdGJKSignedDist`);
   it was added as a second baseline, calibrated in the same way (1e-6). The support functions are the authors' for all methods.
5. No-shortcut version: a copy of the header with the condition switched off at build time, and `return_on_subroutine_converge=false`,
   which is Algorithm 3 of the paper.
6. First demo run, a repetition and a run with another seed: C2 fails in the same cell every time.
7. Unit tests: `ctest` in `build/` finds none ("No test configuration file found!", exit code 0), because `enable_testing()` is only called in
   `test/`; in `build/test` it runs 255. With `enable_testing()` added before `add_subdirectory(test)` in the top `CMakeLists.txt`, `ctest` in
   `build/` lists all 255 (tried in a container, not part of the image).
8. After the result was known: direction error against depth error case by case, a search for settings that give the paper's values, and the
   speed of the new EPA under other conventions (see below).

## Result

Criteria: C1, C3, C4, C5, C6 pass; **C2 and C7 fail**.

```
[demo] pass: C1 depth error <= 2x paper, 9 cells
[demo] FAIL: C2 direction error <= 2x paper, 9 cells
[demo] pass: C3 status OK in >= 99.9 % (0 failures in 330000)
[demo] pass: C4 speed ratio >= half of paper, 9 cells
[demo] pass: C5 polyhedra: speed ratio >= 3
[demo] pass: C6 ablation: calls and time ratio >= 1.5
[demo] RESULT: FAIL
```

Primitive shapes, 10000 poses per cell, guess 5 / 25 / 45 deg off (first run, seed 1; paper in brackets):

| | sphere-sphere | capsule-capsule | sphere-capsule |
| --- | --- | --- | --- |
| Depth error, um | 0.96 / 1.04 / 0.99 (0.91 / 1.02 / 1.03) | 1.23 / 1.27 / 1.29 (1.09 / 1.12 / 1.12) | 1.17 / 1.16 / 1.17 (1.26 / 1.31 / 1.30) |
| Direction error, mrad | 3.01 / **3.32** / 3.08 (1.82 / 1.38 / 1.93) | 2.52 / 2.59 / 2.62 (3.19 / 3.42 / 3.23) | 2.84 / 2.85 / 2.89 (2.25 / 2.31 / 2.30) |
| Time, us | 1.73 / 1.96 / 2.28 (1.9 / 2.1 / 2.3) | 1.78 / 2.17 / 2.34 (1.6 / 1.9 / 2.0) | 2.00 / 2.40 / 2.53 (2.0 / 2.2 / 2.4) |
| libccd 2.1, us | 162 (85.1) | 46.0 (39.5) | 86.4 (61.5) |
| FCL's corrected EPA, us | 79.0 | 46.8 | 59.7 |
| Speed ratio libccd/ours | 93 / 83 / 71 (45 / 41 / 37) | 26 / 21 / 20 (25 / 21 / 20) | 43 / 36 / 34 (31 / 28 / 26) |
| Speed ratio FCL's EPA/ours | 46 / 40 / 35 | 26 / 22 / 20 | 30 / 25 / 24 |
| EPA depth error, um | libccd median 1.31, FCL mean 0.54 (1.58) | 0.95, 0.36 (0.39) | 1.14, 0.47 (1.72) |

Seed 2: depth error 0.98-1.32 um, direction error 2.51-3.26 mrad. Times are means over 10000 poses, median of 7 interleaved repetitions,
on a shared host; between the runs they changed by up to 53 %, the ratios to FCL's EPA by up to 27 %.

Sphere polyhedron against capsule (range over 12 vertex counts, 32 to 2452, three runs):

| | here | paper |
| --- | --- | --- |
| Speed ratio libccd/ours, 5 deg | 15.3 down to 6.8 | text "6-10x"; about 14 to 6 in the figure |
| Speed ratio libccd/ours, 45 deg | 11.4 down to 5.1 | about 14 to 5 in the figure |
| Support calls with / without shortcut, 45 deg | 38-48 / 83-113 (2.2-2.35x) | about 39-41 / 82-87 (figure) |
| Time without / with shortcut | 2.0-2.4x | 2-3x |

**Direction error (C2).** 3.3 mrad for three seeds (bootstrap standard deviation 0.05), so it is not chance. For two spheres whose radii sum to
R = 1 m, a direction off by phi makes the depth D larger by D(R-D)/R phi^2/2. This holds in each of our 30000 cases: the depth error is this
term plus a rest between 0 and 1 um (the tolerance). On average the term is 0.75-0.82 um and the rest 0.20-0.22 um. The error is
large where the term is flat: 13-14 mrad below 1 cm of penetration, 2.5 mrad between 0.1 and 0.5 m. If every case had the paper's 1.38 mrad, the
term would be 0.24 um at most, against 1.02 um in Table I, so some setting probably differs from ours. What we tried afterwards:

| Sphere-sphere, 5 / 25 / 45 deg | Depth error, um | Direction error, mrad |
| --- | --- | --- |
| Paper | 0.91 / 1.02 / 1.03 | 1.82 / 1.38 / 1.93 |
| Default of the code, tolerance 1e-6 (ours, above) | 0.96 / 1.04 / 0.99 | 3.01 / 3.32 / 3.08 |
| `return_on_subroutine_converge=false`, 1e-6 | 0.32 / 0.32 / 0.30 | 0.98 / 0.98 / 0.96 |
| `return_on_subroutine_converge=false`, 3e-6 | 0.90 / 0.82 / 0.89 | 1.57 / 1.52 / 1.57 |
| Radius 2 m instead of 0.5 m | 0.95 / 0.94 / 0.90 | 1.39 / 1.48 / 1.35 |

Single precision and other ranges of the poses do not explain it. A joint search over the three pairs (768 combinations of tolerance,
early return, capsule size, pose range, rotation sampling and returned direction) found no exact match. The two closest, both with
`return_on_subroutine_converge=false`, tolerance 3e-6 and capsules of radius 0.25 m, have all 18 cells of Tables I and II within a factor of 1.5. This is a hint
only: it was found by looking at the paper's values, and it does not change C2. The supplemental document was not found.

**Unit tests (C7).** 251 of 255 pass with `ctest`; run as whole programs, 60 of 65 pass. Which random tests fail depends on the state of
`rand()`. All failures compare two methods on random poses, and the disagreements are borderline: box-box, octree and height-map cases flip when
a box changes by 0.03 to 1 um, the sphere-capsule case has an overlap of 0.53 um. In 4 million box pairs there were 4 disagreements. The
fifth program compares a cylinder with its tetrahedron mesh, which is a few mm smaller (radius 1 m); the two cases flip when the cylinder shrinks by at most 1 cm. No fault of the library was found here.
The four `ctest` failures were the same, with the same values, in two more runs.

| ctest failure | program run as a whole |
| --- | --- |
| BoxPairCCD.BoxRandomTest | passes |
| OctreePairTranslationalCollision.RandomOctreeTest | fails |
| HeightMapShapeTranslationalCollision.RandomTest | fails |
| HeightMapOctreeTranslationalTest.PrimitiveTest | fails |
| (passes) | ShapePairCCD.SphereCapsuleTest fails |
| (passes) | MakeCylinderBvhMeshTest.testBoxCylinderBVHModelOfTetrahedronCollision fails |

**Exact depth (not in the paper).** Exact depths were computed in Python from the convex hull of the Minkowski difference (code checked against closed
forms), 400 poses for each of 7 pairs. Share of the runs within 10 um of the exact depth, two seeds:

| Pair | ours 5 deg | ours 45 deg | ours, centroid guess | EPA (new, and FCL's corrected) |
| --- | --- | --- | --- | --- |
| box-box | 100-100 % | 84-85 % | 87 % | 100 % |
| sphere-box | 99-100 % | 99-100 % | 98-99 % | 100 % |
| sphere polyhedron-capsule | 100 % | 94 % | 95-97 % | 100 % |
| two sphere polyhedra | 97 % | 75-77 % | 89 % | 100 % |

- The displacement returned for the 45 deg guess separated the shapes in every case, so it is a safe upper bound of the depth.
- The other runs end in a local optimum, up to 0.16 m too deep with a guess 45 deg off. In 284 of 288 such cases between polytopes the
  result is a true local minimum of the depth, which is what the paper promises ("locally optimal"). The paper's primitives hardly
  show this (at most 2 of 10000 capsule pairs), but its polyhedra do: with 45 deg, 4-6 % of the runs are over 0.1 mm deeper than EPA.
  The paper reports no errors for the polyhedra.
- The original FCL 0.7 is exact with `fcl::distance` (EPA). Its `fcl::collide` uses the MPR of libccd and is often not minimal
  (25-75 % of the runs within 10 um for the pairs without closed form).
- The new EPA of the library, with a limit of 1000 faces, is exact in all cases of this check.
- Speed of the new EPA: the README calls it 2x faster than libccd in the original FCL. This depends on the convention. Against the EPA of FCL 0.7 with
  FCL's own support functions (`GJKSignedDistance`), the new GJK and EPA (127 faces) were 1.4-2.2 times faster with a polytope cache and 0.8-2.1 times
  without it, over seven pairs and two rounds; for sphere-sphere, sphere-capsule and capsule-capsule with the cache it was 1.5-2.2. So the claim is
  plausible. With the new library's support functions in both (as in our tables, to compare only the algorithms) the two take about the same time (0.6-1.1
  without cache, 1.0-1.1 with it). `-march=native` changes little; in single precision the new EPA was up to 1.7 times slower for the capsule pairs.
- Face limit: `cvx_collide::EPA` has a default of 127 faces. When they run out it returns the status `MallocFailed` with its best estimate: up to 9 % of the
  sphere and capsule pairs (464 of 5000 sphere pairs, 171 of them more than 10 um off, at worst 27 mm). `GJKSolver`, which `fcl::collide` uses, has 256
  faces (45 of 5000 sphere pairs, at worst 4.9 mm) and accepts every status but `Failed`, so the caller gets the estimate without a notice. Through
  `fcl::collide` itself the effect is small, because sphere pairs use closed forms: 30 of 20000 capsule pairs and 8 of 20000 ellipsoid
  pairs were more than 10 um off, at worst 0.8 mm. The limit is a constructor argument (`epa_max_face_num` in `GJKSolver`); we found no text about this status.
- `mpr_refine_benchmark` prints similar times for the method and "EPA" (25 and 27 ms for 10000 sphere pairs). That is the retired EPA of
  FCL, which stopped early with `InvalidHull` in 39-98 % of our polytope cases, so its time is not a fair reference.

## How to reproduce

```
git clone -b osrr-replication https://github.com/OpenSourceRoboticsRepos/weigao95__mind-fcl.git
cd weigao95__mind-fcl
docker build -t osrr/weigao95__mind-fcl:demo .
docker run --rm osrr/weigao95__mind-fcl:demo                               # about 3 min, ends with RESULT: FAIL (C2)
docker run --rm -e SEED=2 osrr/weigao95__mind-fcl:demo
docker run --rm osrr/weigao95__mind-fcl:demo docker/run_tests.sh           # 251 of 255 pass
docker run --rm osrr/weigao95__mind-fcl:demo build/test/mpr_refine_benchmark        # authors' timing
```

Raw tables: `-e OUT_DIR=/out -v <out>:/out` (writable for the user of the container). The demo ends with exit code 1, because C2 fails.

## Limitations / notes

- The benchmark is ours, written from the paper; shape sizes, pose distribution and the libccd tolerance are our choices.
- The comparison with DEEP (about 2x in the paper) was not made: the authors' implementation is not released.
- The CPU (i7-11700KF, containers limited to 3 cores) differs from the authors', and the host was shared.
- The first image build took 22 minutes, 9 of them for packages over a slow line.

## Reviewer note (2026-12-24)

Checked from the raw files: Tables I to III and the 12 polyhedra rows of both seeds, 251 passed and 4 failed tests, the criterion file and its amendment (made after the libccd
calibration, C1-C7 unchanged). The exact depths of the 800 box pairs were computed again with the separating-axis theorem (own code): the new EPA agrees in every case,
and the method never returns less than the exact depth. The shares of local optima were recounted for all seven pairs (box-box 84-85 % within 10 um for the 45 deg guess, largest excess 0.162 m).
For two spheres with radii that sum to 1 m, a direction error phi changes the depth D by about D(1-D) phi^2/2; at mid depth the measured 2.5 mrad gives 0.7-0.8 um,
so our two error measures fit together. The benchmark is our own code, C2 and C7 are not met: the result stays **partial**.
