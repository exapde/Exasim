// NewtonGMRESfirst / NewtonGMRESgrowth schedule and validation (backend/Solution/newton_gmres_cap.hpp).
#include "../../backend/Solution/newton_gmres_cap.hpp"
#include "../../include/composite_config.hpp"
#include <cstdint>
#include <cstdio>
#include <limits>

static int failures = 0;
#define EXPECT(cond) do { if (!(cond)) { std::printf("FAIL %s:%d %s\n", __FILE__, __LINE__, #cond); ++failures; } } while (0)

static bool rejects(double first, double growth) {
  try { exasim::NewtonGmresCap::make(first, growth); } catch (const std::invalid_argument&) { return true; }
  return false;
}
static bool growthRejected(const char* text) {
  try { exasim::parseNewtonGmresGrowth(text); } catch (const std::invalid_argument&) { return true; }
  return false;
}
// pdeapp.txt readers parse NewtonGMRESfirst with this call (all three readers).
static bool firstRejected(const char* text) {
  try { exasim::composite::parseInteger(text, "NewtonGMRESfirst", 0, exasim::kNewtonGmresFirstMax); }
  catch (const std::exception&) { return true; }
  return false;
}

int main() {
  using exasim::NewtonGmresCap;
  // Disabled (the default configuration): configured limit everywhere.
  auto off = NewtonGmresCap::make(0, 0);
  EXPECT(!off.enabled());
  EXPECT(off.limit(85, 0) == 85 && off.limit(85, 3) == 85);
  // First iteration only.
  auto a = NewtonGmresCap::make(10, 0);
  EXPECT(a.limit(85, 0) == 10 && a.limit(85, 1) == 85 && a.limit(85, 5) == 85);
  EXPECT(a.limit(6, 0) == 6);  // never above the configured limit
  // Geometric growth, clamped at the configured limit: 10, 20, 40, 80, 85.
  auto g = NewtonGmresCap::make(10, 2);
  EXPECT(g.limit(85, 0) == 10 && g.limit(85, 1) == 20 && g.limit(85, 2) == 40);
  EXPECT(g.limit(85, 3) == 80 && g.limit(85, 4) == 85 && g.limit(85, 30) == 85);
  EXPECT(NewtonGmresCap::make(10, 1.5).limit(85, 1) == 15);
  EXPECT(NewtonGmresCap::make(7, 1.5).limit(85, 1) == 11);  // ceil(10.5)
  // Growth without a first cap does nothing.
  EXPECT(!NewtonGmresCap::make(0, 2).enabled());
  // Invalid configuration.
  EXPECT(rejects(-1, 0) && rejects(10.5, 0) && rejects(100001, 0) && rejects(0.5, 0));
  EXPECT(rejects(10, 1) && rejects(10, 0.5) && rejects(10, -2) && rejects(10, 1001));
  // Restore guard, for both solver integer widths (EXASIM_INT64 uses std::int64_t).
  int limit = 85;
  { exasim::GmresLimitRestore r(limit); limit = g.limit(r.nominal, 0); }
  EXPECT(limit == 85);
  std::int64_t limit64 = 85;
  { exasim::GmresLimitRestore r(limit64); limit64 = g.limit(r.nominal, 1); EXPECT(limit64 == 20); }
  EXPECT(limit64 == 85);

  // app.solversparam layout: a schedule is read only from the marked trailer.
  using exasim::decodeNewtonGmres;
  const double M = exasim::kNewtonGmresMarker;
  const double fixed4[] = {1e-6, 1e-3, 1e-3, 0.5};
  EXPECT(!decodeNewtonGmres(fixed4, 4).enabled());
  // Legacy files: user extras straight after the four fixed values are never a schedule.
  const double legacy[] = {1e-6, 1e-3, 1e-3, 0.5, 10, 2};
  EXPECT(!decodeNewtonGmres(legacy, 6).enabled());
  const double legacyBad[] = {1e-6, 1e-3, 1e-3, 0.5, 0.5, 0};  // made HDG runs throw before
  EXPECT(!decodeNewtonGmres(legacyBad, 6).enabled());
  const double legacyLong[] = {1e-6, 1e-3, 1e-3, 0.5, 10, 2, 7, 8, 9};
  EXPECT(!decodeNewtonGmres(legacyLong, 9).enabled());
  // New files: trailer after (possibly empty) extras.
  const double plain[] = {1e-6, 1e-3, 1e-3, 0.5, 10, 2, M};
  auto p = decodeNewtonGmres(plain, 7);
  EXPECT(p.first == 10 && p.growth == 2);
  const double withExtras[] = {1e-6, 1e-3, 1e-3, 0.5, 0.0, 0.0, 12, 1.5, M};
  auto x = decodeNewtonGmres(withExtras, 9);
  EXPECT(x.first == 12 && x.growth == 1.5);
  const float asFloat[] = {1e-6f, 1e-3f, 1e-3f, 0.5f, 12.f, 1.5f, float(M)};  // USE_FLOAT
  EXPECT(decodeNewtonGmres(asFloat, 7).first == 12);
  // Writers append nothing without a schedule, and the trailer round-trips.
  std::vector<double> v(fixed4, fixed4 + 4);
  exasim::appendNewtonGmres(v, 0, 0);
  EXPECT(v.size() == 4);
  v.push_back(3.0);  // a user extra
  exasim::appendNewtonGmres(v, 25, 2);
  EXPECT(v.size() == 8 && decodeNewtonGmres(v.data(), 8).first == 25 && v[4] == 3.0);
  const double markedBad[] = {1e-6, 1e-3, 1e-3, 0.5, 10.5, 0, M};
  bool threw = false;
  try { decodeNewtonGmres(markedBad, 7); } catch (const std::invalid_argument&) { threw = true; }
  EXPECT(threw);

  // pdeapp.txt values: strict scalars, validated before they reach app.bin.
  EXPECT(exasim::parseNewtonGmresGrowth(" 1.5 ") == 1.5 && exasim::parseNewtonGmresGrowth("0") == 0);
  EXPECT(exasim::parseNewtonGmresGrowth("2") == 2);
  EXPECT(growthRejected("nan") && growthRejected("inf") && growthRejected("1") && growthRejected("0.5"));
  EXPECT(growthRejected("1001") && growthRejected("2 3") && growthRejected("[2]") && growthRejected(""));
  EXPECT(!firstRejected("10") && !firstRejected(" 0 ") && !firstRejected("100000"));
  EXPECT(firstRejected("10.5") && firstRejected("nan") && firstRejected("inf") && firstRejected("-1"));
  EXPECT(firstRejected("100001") && firstRejected("1e12") && firstRejected("10 20") && firstRejected("[10]"));
  if (failures) return 1;
  std::printf("NEWTON_GMRES_CAP_TEST passed\n");
  return 0;
}
