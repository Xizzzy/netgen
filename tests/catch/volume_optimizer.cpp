#include <catch2/catch.hpp>
#include <meshing.hpp>

#include <array>
#include <cstdint>
#include <cstdlib>
#include <random>
#include <stdexcept>
#include <string>

using namespace netgen;

namespace
{
  struct NativeState
  {
    ~NativeState() { SetVolumeOptimizer({}); }
  };

  MeshingParameters Parameters(const std::string & operations)
  {
    MeshingParameters mp;
    mp.parallel_meshing = false;
    mp.nthreads = 1;
    mp.optimize3d = operations;
    mp.optsteps3d = 2;
    return mp;
  }

  struct Cube
  {
    Mesh mesh;
    PointIndex inner;

    explicit Cube(Point<3> center = Point<3>(0.125, 0.25, 0.375))
    {
      const double corners[8][3] = {
        {0,0,0}, {1,0,0}, {1,1,0}, {0,1,0},
        {0,0,1}, {1,0,1}, {1,1,1}, {0,1,1}
      };
      std::array<PointIndex, 8> vertices;
      for (int i = 0; i < 8; ++i)
        vertices[i] = mesh.AddPoint(Point<3>(corners[i][0], corners[i][1], corners[i][2]));
      inner = mesh.AddPoint(center);

      // Outward triangles, with matching diagonals on opposite faces.
      const int triangles[12][3] = {
        {0,2,1}, {0,3,2}, {4,5,6}, {4,6,7},
        {0,1,5}, {0,5,4}, {1,2,6}, {1,6,5},
        {3,7,6}, {3,6,2}, {0,4,7}, {0,7,3}
      };
      for (int face = 0; face < 6; ++face)
      {
        auto fd = mesh.AddFaceDescriptor(FaceDescriptor(face+1, 1, 0, face+1));
        for (int half = 0; half < 2; ++half)
        {
          const auto & tri = triangles[2*face+half];
          Element2d surface(vertices[tri[0]], vertices[tri[1]], vertices[tri[2]]);
          surface.SetIndex(fd);
          mesh.AddSurfaceElement(surface);

          // Positive volume is minus the determinant divided by six.
          Element tet(TET);
          tet[0] = vertices[tri[0]];
          tet[1] = vertices[tri[1]];
          tet[2] = vertices[tri[2]];
          tet[3] = inner;
          tet.SetIndex(VolumeRegionIndex::FromNr1(1));
          REQUIRE(tet.Volume(mesh.Points()) > 0.0);
          mesh.AddVolumeElement(tet);
        }
      }
      mesh.SetLocalH(Point<3>(0,0,0), Point<3>(1,1,1), 0.3);
      mesh.SetGlobalH(1.0);
      REQUIRE(mesh.GetNP() == 9);
      REQUIRE(mesh.GetNE() == 12);
      REQUIRE(mesh.GetNSE() == 12);
    }
  };

  bool Equal(const Mesh & a, const Mesh & b)
  {
    if (a.GetNP() != b.GetNP() || a.GetNE() != b.GetNE() || a.GetNSE() != b.GetNSE())
      return false;
    for (auto pi : a.Points().Range())
      for (int d = 0; d < 3; ++d)
        if (a.Point(pi)(d) != b.Point(pi)(d)) return false;
    for (auto ei : a.VolumeElements().Range())
    {
      const auto x = a[ei], y = b[ei];
      if (x.GetType() != y.GetType() || x.GetNP() != y.GetNP() || x.GetIndex() != y.GetIndex())
        return false;
      for (int v = 0; v < x.GetNP(); ++v)
        if (x[v] != y[v]) return false;
    }
    return true;
  }

  std::uint64_t Seed()
  {
    if (const char * value = std::getenv("TEST_SEED"))
    {
      const std::string text(value);
      INFO("TEST_SEED=" << text);
      REQUIRE_FALSE(text.empty());
      REQUIRE(text.find_first_not_of("0123456789") == std::string::npos);
      return std::stoull(text, nullptr, 10);
    }
    if (const char * value = std::getenv("GITHUB_SHA"))
    {
      const std::string prefix = std::string(value).substr(0, 12);
      REQUIRE(prefix.size() == 12);
      REQUIRE(prefix.find_first_not_of("0123456789abcdefABCDEF") == std::string::npos);
      return std::stoull(prefix, nullptr, 16);
    }
    std::random_device random;
    const auto high = std::uint64_t(random());
    return (high << 32) ^ std::uint64_t(random());
  }

  template <typename Error>
  void CheckException(const MeshingParameters & mp)
  {
    CAPTURE(mp.optimize3d);
    Cube native, actual;
    CHECK(OptimizeVolume(mp, native.mesh) == MESHING3_OK);
    int calls = 0;
    SetVolumeOptimizer([&](const MeshingParameters &, Mesh &) -> bool {
      ++calls;
      throw Error("volume optimizer failure");
    });
    auto result = MESHING3_GIVEUP;
    CHECK_NOTHROW(result = OptimizeVolume(mp, actual.mesh));
    CHECK(result == MESHING3_OK);
    CHECK(calls == 1);
    CHECK(Equal(actual.mesh, native.mesh));
  }
}

TEST_CASE("Native volume optimization changes the fixture reproducibly", "[volume_optimizer]")
{
  NativeState reset;
  const auto mp = Parameters(GENERATE("m", "cmdDmustm"));
  CAPTURE(mp.optimize3d);
  Cube input, first, second;
  CHECK(OptimizeVolume(mp, first.mesh) == MESHING3_OK);
  CHECK(OptimizeVolume(mp, second.mesh) == MESHING3_OK);
  REQUIRE_FALSE(Equal(first.mesh, input.mesh));
  CHECK(Equal(first.mesh, second.mesh));
}

TEST_CASE("Clearing the volume optimizer restores native optimization", "[volume_optimizer]")
{
  NativeState reset;
  const auto mp = Parameters(GENERATE("m", "cmdDmustm"));
  CAPTURE(mp.optimize3d);
  Cube native, actual;
  CHECK(OptimizeVolume(mp, native.mesh) == MESHING3_OK);
  int calls = 0;
  SetVolumeOptimizer([&](const MeshingParameters &, Mesh &) { ++calls; return true; });
  SetVolumeOptimizer({});
  CHECK(OptimizeVolume(mp, actual.mesh) == MESHING3_OK);
  CHECK(calls == 0);
  CHECK(Equal(actual.mesh, native.mesh));
}

TEST_CASE("A successful no-op volume optimizer bypasses native passes", "[volume_optimizer]")
{
  NativeState reset;
  const auto mp = Parameters(GENERATE("m", "cmdDmustm"));
  const double x = GENERATE(0.125, 0.015625);
  CAPTURE(mp.optimize3d, x);
  const Point<3> center(x, 0.25, 0.375);
  Cube input(center), actual(center), native(center);
  CHECK(OptimizeVolume(mp, native.mesh) == MESHING3_OK);
  REQUIRE_FALSE(Equal(native.mesh, input.mesh));
  int calls = 0;
  SetVolumeOptimizer([&](const MeshingParameters & parameters, Mesh & mesh) {
    ++calls;
    CHECK(&parameters == &mp);
    CHECK(&mesh == &actual.mesh);
    return true;
  });
  for (int invocation = 1; invocation <= 2; ++invocation)
  {
    CHECK(OptimizeVolume(mp, actual.mesh) == MESHING3_OK);
    CHECK(calls == invocation);
    CHECK(Equal(actual.mesh, input.mesh));
  }
}

TEST_CASE("A successful volume optimizer preserves exactly its mesh edit", "[volume_optimizer]")
{
  NativeState reset;
  const auto mp = Parameters(GENERATE("m", "cmdDmustm"));
  CAPTURE(mp.optimize3d);
  const Point<3> edited(0.25, 0.25, 0.375);
  Cube actual, expected(edited), native(edited);
  CHECK(OptimizeVolume(mp, native.mesh) == MESHING3_OK);
  REQUIRE_FALSE(Equal(native.mesh, expected.mesh));
  int calls = 0;
  SetVolumeOptimizer([&](const MeshingParameters &, Mesh & mesh) {
    ++calls;
    for (int d = 0; d < 3; ++d) mesh.Point(actual.inner)(d) = edited(d);
    return true;
  });
  CHECK(OptimizeVolume(mp, actual.mesh) == MESHING3_OK);
  CHECK(calls == 1);
  CHECK(Equal(actual.mesh, expected.mesh));
}

TEST_CASE("A declining volume optimizer falls back to native passes", "[volume_optimizer]")
{
  NativeState reset;
  const auto mp = Parameters(GENERATE("m", "cmdDmustm"));
  CAPTURE(mp.optimize3d);
  Cube native, actual;
  CHECK(OptimizeVolume(mp, native.mesh) == MESHING3_OK);
  int calls = 0;
  SetVolumeOptimizer([&](const MeshingParameters &, Mesh &) { ++calls; return false; });
  CHECK(OptimizeVolume(mp, actual.mesh) == MESHING3_OK);
  CHECK(calls == 1);
  CHECK(Equal(actual.mesh, native.mesh));
}

TEST_CASE("A runtime_error from the volume optimizer falls back", "[volume_optimizer]")
{
  NativeState reset;
  CheckException<std::runtime_error>(Parameters(GENERATE("m", "cmdDmustm")));
}

TEST_CASE("An Exception from the volume optimizer falls back", "[volume_optimizer]")
{
  NativeState reset;
  CheckException<netgen::Exception>(Parameters(GENERATE("m", "cmdDmustm")));
}

TEST_CASE("Volume optimizer outcomes agree for seeded interior points", "[volume_optimizer]")
{
  NativeState reset;
  const auto seed = Seed();
  INFO("Replay with TEST_SEED=" << seed);
  const auto mp = Parameters(GENERATE("m", "cmdDmustm"));
  std::mt19937_64 random(seed);
  for (int sample = 0; sample < 6; ++sample)
  {
    CAPTURE(seed, sample, mp.optimize3d);
    Point<3> center;
    // Explicit conversion keeps samples independent of distribution implementations.
    for (int d = 0; d < 3; ++d) center(d) = 0.125 + 0.25 * double(random() >> 11) * 0x1.0p-53;
    Cube input(center), native(center);
    SetVolumeOptimizer({});
    CHECK(OptimizeVolume(mp, native.mesh) == MESHING3_OK);
    REQUIRE_FALSE(Equal(native.mesh, input.mesh));
    for (int mode = 0; mode < 5; ++mode)
    {
      CAPTURE(mode);
      SetVolumeOptimizer({});
      Cube actual(center);
      int calls = 0;
      if (mode != 0)
        SetVolumeOptimizer([&](const MeshingParameters &, Mesh &) -> bool {
          ++calls;
          if (mode == 2) throw std::runtime_error("volume optimizer failure");
          if (mode == 3) throw netgen::Exception("volume optimizer failure");
          return mode == 4;
        });
      auto result = MESHING3_GIVEUP;
      CHECK_NOTHROW(result = OptimizeVolume(mp, actual.mesh));
      CHECK(result == MESHING3_OK);
      CHECK(calls == (mode == 0 ? 0 : 1));
      CHECK(Equal(actual.mesh, mode == 4 ? input.mesh : native.mesh));
    }
  }
}
