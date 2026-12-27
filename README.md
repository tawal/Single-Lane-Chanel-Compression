# Single-Lane-Chanel-Compression

Compresses a **single-lane glider stream** (such as a slow-salvo construction produced by
`slsparse`) in time: it shortens the gaps between consecutive gliders as much as it can while the
stream still produces **the same result**. Single C++11 source file, built on
[lifelib](https://gitlab.com/apgoucher/lifelib).

## Requirements

* g++ with C++11 support.
* lifelib headers: a directory that contains a `lifelib/` folder (for example your `slmake` checkout).

## Build

From the directory that contains `lifelib/`:

```sh
g++ -std=c++11 -O3 -march=native -Wall -Wextra SLC_Compress.cpp -o SLC_Compress
```

From elsewhere, add `-I/path/to/directory/containing/lifelib`.

## Usage

```sh
./SLC_Compress input.rle output.rle [dist=61] [look=8] [mem=160]
```

| Argument | Default | Minimum | Meaning |
|---|---|---|---|
| `dist` | 61 | 14 | smallest gap allowed between two gliders, in ticks |
| `look` | 8 | 1 | number of gliders simulated in each test |
| `mem`  | 160 | 32 | memory for the Life engine, in MB |

Arguments are positional: to set `look`, you must also give `dist`.

## Input

One RLE file containing **only the seed and the glider stream**:

* all gliders move in the same diagonal direction (NW, NE, SE or SW) on **the same lane**;
  any phase is accepted,
* gliders do not touch (8-neighbourhood) the seed or each other,
* everything that is not a glider of the stream is the seed, which must not contain moving objects.

The direction is detected automatically and reported:

```
Gliders found: NW 0, NE 0, SE 642, SW 0. Stream direction: SE.
```

## Output

* Same orientation as the input.
* Compressed single lane chanel

## How it works

1. The stream direction is detected. The program works on a mirrored copy where the stream moves
   NW (Life's rule is symmetric) and mirrors the result back.
2. A first pass replays the original construction and measures when each glider reaches the machine.
3. Gliders are then processed in order. For each one, every gap reduction is tried, largest first,
   and the first one giving exactly the same state as the original is kept. The next `look` gliders
   are simulated in each test.
4. The complete original and compressed streams are simulated and compared (`GLOBAL CHECK`).

## Choosing `look`

A larger window can only find as much compression or more, and takes longer. Measured on a
642-glider stream (2.3 GHz Xeon, lifelib 2.5.6, CPU time, about ±20% between runs):

| `look` | Compression | CPU time |
|---|---|---|
| 3 | 9123 ticks | 20-24 s |
| 6 | 9431 ticks | about 31 s |
| 8 | 9431 ticks | 35-50 s |

To check that nothing more can be gained on another stream, try a larger `look`, then run the
program again on its own output.

## Interrupted runs

`<output>.ckpt` is updated every 25 gliders. Run the same command again to resume. The file is
removed after a successful run.

## Exit status

| Code | Meaning |
|---|---|
| 0 | success |
| 1 | usage or input error |
| 2 | a self-check failed, or no working distance was found |
| 3 | global check failed (the output is written and marked `FAILED`: do not use it) |
| 4 | internal coordinate error |
