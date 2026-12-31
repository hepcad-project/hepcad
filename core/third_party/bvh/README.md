# bvh v2

Header-only BVH library by Arsène Pérard-Gayot, MIT licence (`LICENSE`), https://github.com/madmann91/bvh.

`core/include/hepcad/third_party/bvh/v2/` holds the headers of upstream's `src/bvh/v2` at commit
ad9f7ee3fa54014cef8e789a8d45a3c2e7a117d0 (2026-10-16), taken on 2026-12-15. Upstream's `CMakeLists.txt` of that
directory is kept here as `upstream-CMakeLists.txt`, out of the include tree. `tri.h`, `sphere.h` and `c_api/` are
left out, because nothing here uses them.

Our changes are recorded in `hepcad-changes.patch` (diff from upstream to this copy; apply it with `patch -p1` in a
folder that holds upstream's `src/bvh/v2` as `v2/`):

- Every `namespace bvh::v2` holds an `inline namespace hepcad`. Source code still names `bvh::v2::Node` and so on,
  but the mangled names differ from those of any other copy of bvh, such as ROOT's, so the two can never interpose
  on each other's template code when both libraries are loaded.
- The headers include each other as `hepcad/third_party/bvh/v2/...`, and their include guards start with `HEPCAD_`.
  Which copy a file gets therefore never depends on the order of the include path, for the compiler or for cling.
- `SweepSahBuilder` constructs `marks_` at its size instead of resizing it, because GCC 14 at -O3 reports the resize
  of a `std::vector<bool>` as an overflow. The marks start false either way.

`hepcad/core/Bvh2.h` names the inline namespace in its aliases, so a build that gets another copy of bvh does not
compile. Nothing else changes.

The solids' answers and the hybrid sidecars were checked bit-identical to those of the copy before it (ROOT
6.38.04's). Any update is to be measured the same way, with the answer dumps and the sidecar reproducibility test.
