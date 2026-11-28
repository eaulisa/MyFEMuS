#include "Basis.hpp"
#include "CutFemWeight_LS.hpp"
#include <chrono>
#include <iomanip>
#include <iostream>
#include <random>

std::unique_ptr<femus::basis> MakeBasis(GeomElType geometry, FEOrder family);
unsigned Dimension(GeomElType geometry);
long double UnitNode(const femus::basis& basis, unsigned node, unsigned axis);
long double ReferenceValue(const femus::basis& basis, const std::vector<double>& nodal, const std::vector<long double>& point, int derivative);
std::vector<long double> RandomPoint(GeomElType geometry, std::mt19937& random);
void Check(bool condition, const std::string& description);
void CheckNear(long double actual, long double expected, long double tolerance, const std::string& description);

namespace {

std::vector<double> Prolong(const femus::basis& basis, const std::vector<double>& values, GeomElType geometry, const femus::basis& enriched) {
  std::vector<double> result(CutFemLevelSetData::NodalCount(geometry,SECOND));
  std::copy(values.begin(),values.end(),result.begin());
  std::vector<long double> point(Dimension(geometry));
  for(unsigned n = values.size(); n < result.size(); ++n) {
    for(unsigned d = 0; d < point.size(); ++d) point[d] = UnitNode(enriched,n,d);
    result[n] = ReferenceValue(basis,values,point,-1);
  }
  return result;
}

void TestSpace(GeomElType geometry, FEOrder family, const femus::basis& basis, std::mt19937& random) {
  const unsigned dimension = Dimension(geometry), count = CutFemLevelSetData::NodalCount(geometry,family);
  std::uniform_real_distribution<double> distribution(-1,1);
  for(unsigned trial = 0; trial < 3; ++trial) {
    std::vector<double> nodal(count);
    for(double& value : nodal) value = distribution(random);
    const CutFemLevelSetData data(geometry,nodal);
    for(unsigned sample = 0; sample < 12; ++sample) {
      const std::vector<long double> point = RandomPoint(geometry,random);
      const long double expected = ReferenceValue(basis,nodal,point,-1);
      CheckNear(data.Evaluate(point),expected,3e-14L,"native FEMuS value");
      CheckNear(data.EvaluateBernstein(point),expected,3e-14L,"Bernstein value");
      for(unsigned axis = 0; axis < dimension; ++axis) CheckNear(data.EvaluateDerivative(axis,point),ReferenceValue(basis,nodal,point,axis),4e-14L,"native FEMuS derivative");
    }
    for(unsigned axis = 0; dimension > 1 && axis < dimension; ++axis) {
      CutFemLevelSetData slice;
      data.Restrict(axis,0.375L,slice);
      const std::vector<long double> point = RandomPoint(slice.GetGeometry(),random), parent = slice.MapToParent(point);
      CheckNear(slice.Evaluate(point),ReferenceValue(basis,nodal,parent,-1),4e-14L,"native restriction");
      CheckNear(slice.EvaluateBernstein(point),slice.Evaluate(point),2e-15L,"Bernstein restriction");
      for(unsigned d = 0; d < dimension; ++d) CheckNear(slice.GetRootGradient(point)[d],ReferenceValue(basis,nodal,parent,d),4e-14L,"restricted physical component");
      if(dimension == 3) {
        CutFemLevelSetData line;
        slice.Restrict(0,0.625L,line);
        const std::vector<long double> root = slice.MapToParent(line.MapToParent({0.25L}));
        CheckNear(line.Evaluate({0.25L}),ReferenceValue(basis,nodal,root,-1),4e-14L,"two restrictions");
      }
    }
    if(geometry == TET || geometry == TRI || geometry == WEDGE) {
      CutFemLevelSetData chart;
      data.PermuteSimplexVertices({1,0,2,3},chart);
      const std::vector<long double> point = RandomPoint(geometry,random);
      CheckNear(chart.Evaluate(point),ReferenceValue(basis,nodal,chart.MapToParent(point),-1),4e-14L,"simplex chart");
    }
  }
  if(family == FIRST) {
    std::vector<double> positive(count,1);
    const CutFemLevelSetData full(geometry,positive);
    Check(full.GetPhase() == 1 && !full.HasPowerCoefficients(),"vertex sign certificate");
    positive[0] = 0;
    Check(CutFemLevelSetData(geometry,positive).GetPhase() == 0,"vertex contact");
  }
}

std::vector<double> Cut(GeomElType geometry, FEOrder family, const femus::basis& basis, unsigned cut) {
  std::vector<double> result(CutFemLevelSetData::NodalCount(geometry,family));
  const unsigned dimension = Dimension(geometry);
  for(unsigned n = 0; n < result.size(); ++n) {
    std::array<long double,3> p = {};
    for(unsigned d = 0; d < dimension; ++d) p[d] = UnitNode(basis,n,d);
    const long double transverse = dimension == 1 ? 0 : p[0], second = dimension == 3 ? p[1] : 0, height = p[dimension-1];
    result[n] = height-0.375L+0.125L*transverse+0.09375L*second;
    if(cut == 1) result[n] += 0.125L*transverse*height+0.0625L*second*transverse-0.03125L*second*height+(family == FIRST ? 0 : 0.15625L*height*height-0.09375L*transverse*transverse);
    if(cut == 2) result[n] += 0.75L*transverse+0.375L*second-0.1875L+0.125L*transverse*height;
  }
  return result;
}

std::vector<std::vector<double>> Coordinates(GeomElType geometry, FEOrder family, const femus::basis& basis, bool curved) {
  const unsigned dimension = Dimension(geometry), count = CutFemLevelSetData::NodalCount(geometry,family);
  std::vector<std::vector<double>> result(dimension,std::vector<double>(count));
  for(unsigned n = 0; n < count; ++n) {
    std::array<long double,3> p = {};
    for(unsigned d = 0; d < dimension; ++d) p[d] = UnitNode(basis,n,d);
    for(unsigned d = 0; d < dimension; ++d) result[d][n] = 3*p[d]+(dimension > 1 ? 0.75L*p[(d+1)%dimension] : 0)+(curved ? 0.0625L*p[d]*p[(d+1)%dimension]+0.03125L*p[d]*p[d] : 0);
  }
  return result;
}

void Weights(CutFemWeight_LS<double,boost::multiprecision::cpp_bin_float_quad>& rule, const std::vector<double>& nodal, const std::vector<std::vector<double>>& geometry, std::vector<std::vector<double>>& weights, double tolerance = 1e-9) {
  weights.resize(2);
  if(rule.GetDimension() == 3) {
    std::vector<std::vector<double>> normals;
    rule.GetTangentialAndNormalSurfaceWeightsFromNodalGeometry(nodal,geometry,weights[0],weights[1],normals,tolerance,tolerance);
    weights.insert(weights.end(),normals.begin(),normals.end());
  }
  else rule.GetTangentialSurfaceWeightsFromNodalGeometry(nodal,geometry,weights[0],weights[1],tolerance,tolerance);
}

void CompareMoments(const CutFemWeight_LS<double,boost::multiprecision::cpp_bin_float_quad>& rule, GeomElType shape, const std::vector<std::vector<double>>& a, const std::vector<std::vector<double>>& b, long double tolerance = 1e-9L) {
  const unsigned dim = rule.GetDimension(), q = rule.GetCutFEMQuadratureOrder();
  const long double scale = shape == WEDGE ? 2 : (shape == HEX || shape == QUAD || shape == LINE ? 1U<<dim : 1);
  for(unsigned i = 0; i <= q; ++i) for(unsigned j = 0; j <= (dim > 1 ? q-i : 0); ++j) for(unsigned k = 0; k <= (dim == 3 ? q-i-j : 0); ++k) {
    std::vector<long double> difference(a.size(),0), expected(b.size(),0);
    for(unsigned g = 0; g < rule.GetGaussQuadraturePointNumber(); ++g) {
      long double basis = rule.GetGaussWeightPointer()[g]/scale;
      const unsigned exponent[3] = {i,j,k};
      for(unsigned d = 0; d < dim; ++d) {
        long double x = rule.GetGaussCoordinatePointer(d)[g];
        if(shape == HEX || shape == QUAD || shape == LINE || (shape == WEDGE && d == 2)) x = (1+x)/2;
        basis *= std::pow(x,exponent[d]);
      }
      for(unsigned m = 0; m < a.size(); ++m) { difference[m] += basis*(a[m][g]-b[m][g]); expected[m] += basis*b[m][g]; }
    }
    for(unsigned m = 0; m < a.size(); ++m) CheckNear(difference[m]+expected[m],expected[m],tolerance,"fitted unit moment versus enriched cut");
  }
}

long double UnitMoment(GeomElType shape, const std::array<unsigned,3>& power) {
  const unsigned dim = Dimension(shape), simplex = shape == TET ? 3 : (shape == WEDGE || shape == TRI ? 2 : 0);
  long double measure = 1;
  unsigned total = simplex;
  for(unsigned d = 0; d < dim; ++d) {
    if(d < simplex) { total += power[d]; for(unsigned p = 2; p <= power[d]; ++p) measure *= p; }
    else measure /= power[d]+1;
  }
  for(unsigned p = 2; p <= total; ++p) measure /= p;
  return measure;
}

void CheckUnitDomain(GeomElType shape, FEOrder family, CutFemWeight_LS<double,boost::multiprecision::cpp_bin_float_quad>& rule) {
  const unsigned dim = Dimension(shape), degree = rule.GetCutFEMQuadratureOrder();
  std::vector<double> nodal(CutFemLevelSetData::NodalCount(shape,family),1), weights, delta;
  std::vector<long double> h,d;
  rule.GetWeightsFromNodalValues(nodal,weights,delta);
  rule.GetLastIntegratedMoments(h,d);
  for(unsigned i = 0; i <= degree; ++i) for(unsigned j = 0; j <= (dim > 1 ? degree-i : 0); ++j) for(unsigned k = 0; k <= (dim > 2 ? degree-i-j : 0); ++k) {
    const unsigned n = FELevelSetMoments::UnitMomentIndex(dim,i,j,k);
    CheckNear(h[n],UnitMoment(shape,{i,j,k}),5e-15L,"unit reference full-cell monomial");
    CheckNear(d[n],0,1e-18L,"uncut surface");
  }
}

void CheckSimplexCut(GeomElType shape, CutFemWeight_LS<double,boost::multiprecision::cpp_bin_float_quad>& rule) {
  const unsigned dim = Dimension(shape), degree = rule.GetCutFEMQuadratureOrder();
  for(long double radius : {0.25L,0.0000152587890625L}) for(int sign : {-1,1}) {
    std::vector<double> nodal(dim+1,sign*(radius-1)), weights, delta;
    nodal[0] = sign*radius;
    std::vector<long double> h,d;
    rule.GetWeightsFromNodalValues(nodal,weights,delta,1e-14,1e-14);
    rule.GetLastIntegratedMoments(h,d);
    for(unsigned i = 0; i <= degree; ++i) for(unsigned j = 0; i+j <= degree; ++j) for(unsigned k = 0; k <= (dim == 3 ? degree-i-j : 0); ++k) {
      const unsigned n = FELevelSetMoments::UnitMomentIndex(dim,i,j,k), power = i+j+k+dim;
      const long double full = UnitMoment(shape,{i,j,k}), inside = full*std::pow(radius,power), density = full*power*std::pow(radius,power-1);
      const long double reference = sign > 0 ? inside : full-inside;
      Check(std::abs(h[n]-reference) <= 2e-16L*reference && std::abs(d[n]-density) <= 2e-16L*density,"affine simplex cap and delta monomials");
    }
  }
}

long double SectionPrimitive(unsigned power, unsigned taper, long double t) {
  long double integral = 0, coefficient = 1;
  for(unsigned k = 0; k <= taper; ++k) {
    integral += coefficient*std::pow(t,power+k+1)/(power+k+1);
    if(k < taper) coefficient *= -static_cast<long double>(taper-k)/(k+1);
  }
  return integral;
}

void CheckAxisCut(GeomElType shape, FEOrder family, const femus::basis& basis, CutFemWeight_LS<double,boost::multiprecision::cpp_bin_float_quad>& rule, unsigned axis, unsigned cut, bool checkDelta = true) {
  const unsigned dim = Dimension(shape), q = rule.GetCutFEMQuadratureOrder(), simplex = shape == TET ? 3 : (shape == WEDGE || shape == TRI ? 2 : 0);
  const unsigned measure = 1U<<(dim-simplex);
  std::vector<double> nodal(CutFemLevelSetData::NodalCount(shape,family));
  std::vector<std::vector<double>> coordinates(dim,std::vector<double>(CutFemLevelSetData::NodalCount(shape,FIRST)));
  for(unsigned d = 0; d < dim; ++d) for(unsigned n = 0; n < coordinates[d].size(); ++n) coordinates[d][n] = basis.GetXcoarse(n)[d];
  const long double left = cut == 0 ? 0.375L : (cut == 1 ? 0.0078125L : 0.25L), right = 0.75L;
  for(unsigned n = 0; n < nodal.size(); ++n) {
    const long double x = UnitNode(basis,n,axis);
    nodal[n] = cut == 0 ? x-left : (cut == 1 ? left-x : (x-left)*(x-right));
  }
  const unsigned long long warnings = FELevelSetMoments::QuadratureWarningCount();
  std::vector<double> positive, surface;
  std::vector<long double> h, delta;
  if(checkDelta) {
    try { rule.GetWeightsFromNodalValues(nodal,positive,surface,1e-9,1e-9); }
    catch(const std::exception& error) { throw std::runtime_error(std::string("volume and delta: ")+error.what()); }
    rule.GetLastIntegratedMoments(h,delta);
  }
  std::vector<std::vector<double>> fitted;
  try { Weights(rule,nodal,coordinates,fitted); }
  catch(const std::exception& error) { throw std::runtime_error(std::string("physical weights: ")+error.what()); }
  Check(warnings == FELevelSetMoments::QuadratureWarningCount(),"axis cut quadrature warning");
  for(unsigned i = 0; i <= q; ++i) for(unsigned j = 0; j <= (dim > 1 ? q-i : 0); ++j) for(unsigned k = 0; k <= (dim > 2 ? q-i-j : 0); ++k) {
    const std::array<unsigned,3> power = {{i,j,k}};
    unsigned taper = 0;
    if(axis < simplex) { taper = simplex-1; for(unsigned d = 0; d < simplex; ++d) if(d != axis) taper += power[d]; }
    const long double full = UnitMoment(shape,power), factor = full/SectionPrimitive(power[axis],taper,1);
    const long double low = factor*SectionPrimitive(power[axis],taper,left), high = factor*SectionPrimitive(power[axis],taper,right);
    const long double first = factor*std::pow(left,power[axis])*std::pow(1-left,taper), second = cut == 2 ? factor*std::pow(right,power[axis])*std::pow(1-right,taper) : 0;
    const long double slope = cut == 2 ? right-left : 1, volume = cut == 0 ? full-low : (cut == 1 ? low : full-high+low);
    const unsigned row = FELevelSetMoments::UnitMomentIndex(dim,i,j,k);
    if(checkDelta) CheckNear(h[row],volume,1e-9L,"analytic cut volume");
    if(checkDelta) CheckNear(delta[row],(first+second)/slope,1e-9L,"analytic cut delta");
    std::array<long double,5> reconstructed = {};
    for(unsigned gp = 0; gp < rule.GetGaussQuadraturePointNumber(); ++gp) {
      long double weight = rule.GetGaussWeightPointer()[gp]/measure;
      for(unsigned d = 0; d < dim; ++d) {
        long double coordinate = rule.GetGaussCoordinatePointer(d)[gp];
        if(d >= simplex) coordinate = (1+coordinate)/2;
        weight *= std::pow(coordinate,power[d]);
      }
      for(unsigned c = 0; c < fitted.size(); ++c) reconstructed[c] += weight*fitted[c][gp];
    }
    CheckNear(reconstructed[0],volume,1e-9L,"analytic fitted cut volume");
    CheckNear(reconstructed[1],(axis < simplex ? 1 : 2)*(first+second)/(slope*slope),1e-9L,"analytic fitted tangential moment");
    for(unsigned c = 2; c < fitted.size(); ++c) CheckNear(reconstructed[c],c-2 == axis ? ((cut == 0 ? first : -first)+second)/slope : 0,1e-9L,"analytic fitted signed normal moment");
  }
}

void CheckPreparedMetric(const femus::basis& mapping, const std::vector<std::vector<double>>& coordinates, const CutFemLevelSetData& field, const FELevelSetMoments::PreparedMomentWorkspace& workspace) {
  const unsigned dim = field.GetDimension();
  const std::vector<long double> point(dim,0.1875L);
  std::array<std::array<long double,3>,3> jacobian = {};
  for(unsigned d = 0; d < dim; ++d) for(unsigned axis = 0; axis < dim; ++axis) jacobian[d][axis] = ReferenceValue(mapping,coordinates[d],point,axis);
  const std::vector<long double> gradient = field.GetGradient(point);
  for(unsigned d = 0; d < dim; ++d) {
    long double exact = 0;
    for(unsigned axis = 0; axis < dim; ++axis) {
      const unsigned a = (d+1)%dim, b = (d+2)%dim, u = (axis+1)%dim, v = (axis+2)%dim;
      const long double cofactor = dim == 1 ? 1 : dim == 2 ? (d == axis ? 1 : -1)*jacobian[a][u] : jacobian[a][u]*jacobian[b][v]-jacobian[a][v]*jacobian[b][u];
      exact += cofactor*gradient[axis];
    }
    CheckNear(CutFemLevelSetData::EvaluatePolynomial(workspace.metric[d],dim,workspace.metricDegree,point),exact,8e-14L,"independent physical cofactor");
  }
}

void CheckMetricCache(GeomElType shape, FEOrder family, const femus::basis& basis) {
  const unsigned dim = Dimension(shape);
  const std::vector<double> nodal = Cut(shape,family,basis,1);
  CutFemLevelSetData data(shape,nodal);
  FELevelSetMoments::PreparedMomentWorkspace workspace;
  for(FEOrder mappingFamily : {FIRST,SERENDIPITY,SECOND}) {
    if(shape == LINE && mappingFamily == SERENDIPITY) continue;
    const std::unique_ptr<femus::basis> mapping = MakeBasis(shape,mappingFamily);
    std::vector<std::vector<double>> coordinates = Coordinates(shape,mappingFamily,*mapping,false);
    unsigned long long affine = workspace.statistics.affineGeometryPreparations, preparations = workspace.statistics.geometryPreparations;
    FELevelSetMoments::PrepareMetric(data,coordinates,workspace);
    CheckPreparedMetric(*mapping,coordinates,data,workspace);
    Check(workspace.statistics.affineGeometryPreparations == affine+1 && workspace.statistics.geometryPreparations == preparations+1,"affine map detected at its own order");
    std::vector<double> revised = nodal;
    revised[0] += 0.015625;
    CutFemLevelSetData changed(shape,revised);
    FELevelSetMoments::PrepareMetric(changed,coordinates,workspace);
    Check(workspace.statistics.geometryPreparations == preparations+1,"Jacobian survives a level-set change");
    preparations = workspace.statistics.geometryPreparations;
    const unsigned changedNode = coordinates[0].size() == CutFemLevelSetData::NodalCount(shape,FIRST) ? (dim == 1 ? 1U : 2U) : static_cast<unsigned>(coordinates[0].size()-1);
    coordinates[0][changedNode] = std::nextafter(coordinates[0][changedNode],1.0e6);
    FELevelSetMoments::PrepareMetric(changed,coordinates,workspace);
    Check(workspace.statistics.geometryPreparations == preparations+1,"coordinate change invalidates cofactor");
    Check(workspace.affineGeometry,"one-ULP coordinate noise is affine");
    if(mappingFamily == FIRST && (shape == LINE || shape == TRI || shape == TET)) continue;
    preparations = workspace.statistics.geometryPreparations;
    coordinates[0][changedNode] += 1.e-9;
    FELevelSetMoments::PrepareMetric(changed,coordinates,workspace);
    Check(!workspace.affineGeometry,"resolved geometry curvature keeps a varying cofactor");
    CheckPreparedMetric(*mapping,coordinates,changed,workspace);
    FELevelSetMoments::PrepareMetric(data,coordinates,workspace);
    Check(workspace.statistics.geometryPreparations == preparations+1,"curved cofactor survives a level-set change");
  }
}

void RecordEndpointOffset(std::vector<long double>& offsets, const FELevelSetMoments::OuterIntervalPoint& point, const std::vector<unsigned char>& active, std::vector<long double>& values, std::vector<long double>& errors, long double, long double, long double) {
  offsets.push_back(std::abs(point.offset));
  values.assign(active.size(),point.jacobian);
  errors.clear();
}

void TestDefaultEndpointPanels() {
  for(unsigned dimension : {2U,3U}) for(int side : {-1,1}) for(long double shift : {0.L,0.5L}) {
    FELevelSetMoments::OuterInterval interval;
    interval.mapping = side;
    interval.endpoint = side > 0 ? 0 : 1;
    interval.delta = 1;
    interval.exponent = 2;
    interval.exactEndpoint = shift == 0;
    interval.linearFraction = shift;
    std::vector<long double> offsets, total(2), errors(2);
    unsigned evaluations = 0, accepted = 0;
    FELevelSetMoments::OuterIntervalQuadrature::Adaptive(offsets,RecordEndpointOffset,interval,0,1,1e-12L,1e-12L,1e-12L,0,28,200000,evaluations,accepted,dimension,std::vector<unsigned char>(2,1),total,errors);
    const unsigned panels = dimension == 2 ? 4U : 1U;
    Check(accepted == panels && offsets.size() == 15U*panels,"default endpoint panel and GK7/15 node counts");
    for(unsigned i = 1; i <= panels; ++i) {
      const long double s = static_cast<long double>(i)/panels;
      const long double distance = s*(shift+(1-shift)*s);
      unsigned nodes = 0;
      for(long double offset : offsets) if(offset < distance) ++nodes;
      Check(nodes == 15U*i,"default endpoint panels are equally spaced in the transformed coordinate");
    }
  }
}

void TestAffineNodeTolerance() {
  const std::vector<std::array<long double,3>>& nodes = CutFemLevelSetData::GetUnitReferenceNodes(HEX);
  const CutFemLevelSetData data(HEX,std::vector<double>(nodes.size(),1));
  FELevelSetMoments::PreparedMomentWorkspace workspace;
  for(double scale : {1.0/1024,1024.0}) for(double offset : {std::ldexp(1.0,-41),std::ldexp(1.0,-39)}) {
    std::vector<std::vector<double>> geometry(3,std::vector<double>(nodes.size()));
    for(unsigned n = 0; n < nodes.size(); ++n) {
      const long double thin = (nodes[n][2]+(n+1 == nodes.size() ? offset : 0))/256;
      geometry[0][n] = scale*(2+nodes[n][0]-thin);
      geometry[1][n] = scale*(1+nodes[n][1]);
      geometry[2][n] = scale*(1+nodes[n][0]+thin);
    }
    FELevelSetMoments::PrepareGeometry(data,geometry,workspace);
    Check(workspace.affineGeometry == (offset < 1.e-12),"affine tolerance follows the thin rotated axis at either scale");
  }
}

void TestFittedRounding() {
  CutFemWeight_LS<double,boost::multiprecision::cpp_bin_float_quad> fitted(HEX,4,"legendre");
  CutFemWeight_LS<boost::multiprecision::cpp_bin_float_quad,boost::multiprecision::cpp_bin_float_quad> reference(HEX,4,"legendre");
  for(int scale : {-450,-30,0,40,450}) {
    std::vector<long double> positive(35), surface(35);
    for(unsigned n = 0; n < positive.size(); ++n) { positive[n] = std::ldexp(1.0L/(n+1),scale); surface[n] = std::ldexp(n%2 == 0 ? 1.0L/(2*n+1) : -1.0L/(n+1),scale); }
    std::vector<double> h,d;
    std::vector<boost::multiprecision::cpp_bin_float_quad> exactH,exactD;
    fitted.GetWeightsFromExternalMoments(positive,surface,h,d);
    reference.GetWeightsFromExternalMoments(positive,surface,exactH,exactD);
    for(unsigned n = 0; n < h.size(); ++n) Check(h[n] == static_cast<double>(exactH[n]) && d[n] == static_cast<double>(exactD[n]),"fitted double rounding agrees with original high precision");
  }
}

long double TimeWeights(CutFemWeight_LS<double,boost::multiprecision::cpp_bin_float_quad>& rule, const std::vector<double>& nodal, const std::vector<std::vector<double>>& geometry, unsigned step, std::vector<std::vector<double>>& weights) {
  std::vector<double> shifted = nodal;
  for(double& value : shifted) value += std::ldexp(static_cast<double>(step),-18);
  const auto start = std::chrono::steady_clock::now();
  Weights(rule,shifted,geometry,weights);
  return std::chrono::duration<long double,std::milli>(std::chrono::steady_clock::now()-start).count();
}

void CheckFixedAffineHex(const femus::basis& basis, CutFemWeight_LS<double,boost::multiprecision::cpp_bin_float_quad>& rule) {
  std::vector<double> nodal(basis._nc);
  std::vector<std::vector<double>> geometry(3,std::vector<double>(basis._nc)), weights;
  for(unsigned n = 0; n < nodal.size(); ++n) {
    const long double x = UnitNode(basis,n,0), y = UnitNode(basis,n,1), z = UnitNode(basis,n,2);
    nodal[n] = (x-0.5L)*(1+y);
    geometry[0][n] = -2*y;
    geometry[1][n] = x+y+2*z;
    geometry[2][n] = z;
  }
  const unsigned long long preparations = rule.GetPreparedStatistics().affineGeometryPreparations;
  Weights(rule,nodal,geometry,weights,1e-8);
  Check(rule.GetLastHexFallbackWork().usedFixedRule && rule.GetPreparedStatistics().affineGeometryPreparations == preparations+1,"fixed sweeps share one affine geometry preparation");
  // On x=1/2 the mapped gradient is (1+y)(1,2,-4) and the delta density is 1/(1+y).
  const long double inverse = 1/std::sqrt(21.0L), normal = std::log(2.0L)*inverse;
  const std::array<long double,5> expected = {0.5L,4*inverse,normal,2*normal,-4*normal};
  for(unsigned component = 0; component < expected.size(); ++component) {
    long double integral = 0;
    for(unsigned gp = 0; gp < rule.GetGaussQuadraturePointNumber(); ++gp) integral += static_cast<long double>(rule.GetGaussWeightPointer()[gp])*weights[component][gp]/8;
    CheckNear(integral,expected[component],1e-12L,"fixed weights on a rotated and sheared affine HEX");
  }
}

void CheckFixedDistortedHex(const femus::basis& basis, CutFemWeight_LS<double,boost::multiprecision::cpp_bin_float_quad>& rule) {
  std::vector<double> nodal(basis._nc);
  std::vector<std::vector<double>> geometry(3,std::vector<double>(basis._nc)), weights;
  for(unsigned n = 0; n < nodal.size(); ++n) {
    const long double x = UnitNode(basis,n,0), y = UnitNode(basis,n,1), z = UnitNode(basis,n,2);
    nodal[n] = x-0.375L;
    geometry[0][n] = x+0.5L*y*z;
    geometry[1][n] = y;
    geometry[2][n] = z;
  }
  const unsigned long long affine = rule.GetPreparedStatistics().affineGeometryPreparations;
  Weights(rule,nodal,geometry,weights,1e-8);
  Check(rule.GetLastHexFallbackWork().fixedFibers == 49152 && rule.GetPreparedStatistics().affineGeometryPreparations == affine,"fixed rule retains the varying cofactor");
  std::vector<long double> nodes, gauss;
  FELevelSetMoments::LineIntegration::GaussRule(24,nodes,gauss);
  for(unsigned power = 0; power <= 1; ++power) {
    std::array<long double,5> expected = {0.625L/(power+1),0,0,0,0}, actual = {};
    for(unsigned j = 0; j < nodes.size(); ++j) for(unsigned k = 0; k < nodes.size(); ++k) {
      const long double y = nodes[j], z = nodes[k];
      const long double w = gauss[j]*gauss[k]*(power ? y : 1)/std::sqrt(1+0.25L*(z*z+y*y));
      expected[1] += 8*w;
      expected[2] += w;
      expected[3] -= 0.5L*z*w;
      expected[4] -= 0.5L*y*w;
    }
    for(unsigned gp = 0; gp < rule.GetGaussQuadraturePointNumber(); ++gp) {
      const long double y = (1.0L+rule.GetGaussCoordinatePointer(1)[gp])/2;
      const long double w = rule.GetGaussWeightPointer()[gp]*(power ? y : 1)/8;
      for(unsigned c = 0; c < 5; ++c) actual[c] += w*weights[c][gp];
    }
    for(unsigned c = 0; c < 5; ++c) CheckNear(actual[c],expected[c],1e-12L,"fixed weights on a distorted HEX against direct surface quadrature");
  }
}

// The root of z - U h + A z (U-z) stays inside every vertical fiber over the unit triangle.
void GraphParameters(GeomElType shape, FEOrder family, long double x, long double y, long double& upper, long double& h, long double& a, long double& ax, long double& ay) {
  const bool tet = shape == TET;
  upper = tet ? 1-x-y : 1;
  h = tet ? 0.375L : 0.375L+x/8-y/16;
  a = family == FIRST ? 0 : 0.25L;
  ax = ay = 0;
  if(family == SECOND) {
    a += 2*x*y*(tet ? 1 : 1-x-y);
    ax = 2*y*(tet ? 1 : 1-2*x-y);
    ay = 2*x*(tet ? 1 : 1-x-2*y);
  }
}

std::vector<std::array<long double,5>> GraphReference(GeomElType shape, FEOrder family, unsigned degree, long double distortion) {
  std::vector<std::array<long double,5>> moments((degree+1)*(degree+2)*(degree+3)/6);
  std::vector<long double> nodes, gauss;
  FELevelSetMoments::LineIntegration::GaussRule(36,nodes,gauss);
  const bool tet = shape == TET;
  for(unsigned i = 0; i < nodes.size(); ++i) for(unsigned j = 0; j < nodes.size(); ++j) {
    const long double x = nodes[i], y = (1-x)*nodes[j], weight = (1-x)*gauss[i]*gauss[j];
    long double upper,h,a,ax,ay;
    GraphParameters(shape,family,x,y,upper,h,a,ax,ay);
    const long double b = 1+a*upper, gz = std::sqrt(b*b-4*a*upper*h), z = 2*upper*h/(b+gz);
    const long double gx = (tet ? h-a*z : -upper/8)+ax*z*(upper-z), gy = (tet ? h-a*z : upper/16)+ay*z*(upper-z);
    const std::array<long double,3> v = {(1+distortion*z)*gx-gy,2*gx,2*gz-2*(2+distortion*y)*gx};
    const long double surface = weight/(gz*std::hypot(std::hypot(v[0],v[1]),v[2]));
    for(unsigned m = 0; m <= degree; ++m) for(unsigned n = 0; n <= degree-m; ++n) {
      const long double base = std::pow(x,m)*std::pow(y,n);
      long double power = 1, top = upper;
      for(unsigned k = 0; k <= degree-m-n; ++k) {
        std::array<long double,5>& moment = moments[FELevelSetMoments::UnitMomentIndex(3,m,n,k)];
        moment[0] += base*weight*(top-power*z)/(k+1);
        moment[1] += base*power*surface*(tet ? 1 : 2);
        for(unsigned d = 0; d < 3; ++d) moment[d+2] += base*power*surface*v[d];
        power *= z;
        top *= upper;
      }
    }
  }
  return moments;
}

std::array<long double,5> GraphErrors(const CutFemWeight_LS<double,boost::multiprecision::cpp_bin_float_quad>& rule, GeomElType shape, const std::vector<std::vector<double>>& weights, const std::vector<std::array<long double,5>>& reference) {
  const unsigned degree = rule.GetCutFEMQuadratureOrder();
  std::array<long double,5> worst = {};
  for(unsigned i = 0; i <= degree; ++i) for(unsigned j = 0; j <= degree-i; ++j) for(unsigned k = 0; k <= degree-i-j; ++k) {
    std::array<long double,5> actual = {};
    for(unsigned g = 0; g < rule.GetGaussQuadraturePointNumber(); ++g) {
      const long double z = shape == TET ? rule.GetGaussCoordinatePointer(2)[g] : (rule.GetGaussCoordinatePointer(2)[g]+1)/2;
      const long double basis = rule.GetGaussWeightPointer()[g]*std::pow(static_cast<long double>(rule.GetGaussCoordinatePointer(0)[g]),i)*std::pow(static_cast<long double>(rule.GetGaussCoordinatePointer(1)[g]),j)*std::pow(z,k)/(shape == TET ? 1 : 2);
      for(unsigned d = 0; d < 5; ++d) actual[d] += basis*weights[d][g];
    }
    const std::array<long double,5>& expected = reference[FELevelSetMoments::UnitMomentIndex(3,i,j,k)];
    for(unsigned d = 0; d < 5; ++d) worst[d] = std::max(worst[d],std::abs(actual[d]-expected[d])/(d == 0 ? 1 : 1+std::abs(expected[d])));
  }
  return worst;
}

void CheckBoundedGraph(GeomElType shape, FEOrder family, const femus::basis& basis, CutFemWeight_LS<double,boost::multiprecision::cpp_bin_float_quad>& rule, bool distorted, bool benchmark) {
  const std::vector<std::array<long double,3>>& nodes = CutFemLevelSetData::GetUnitReferenceNodes(shape);
  std::vector<double> cut(basis._nc);
  std::vector<std::vector<double>> coordinates(3,std::vector<double>(nodes.size())), weights;
  const long double distortion = distorted ? 0.5L : 0;
  for(unsigned n = 0; n < nodes.size(); ++n) {
    const long double x = nodes[n][0], y = nodes[n][1], z = nodes[n][2];
    coordinates[0][n] = -2*y;
    coordinates[1][n] = x+y+2*z+distortion*y*z;
    coordinates[2][n] = z;
    if(n >= cut.size()) continue;
    long double upper,h,a,ax,ay;
    GraphParameters(shape,family,x,y,upper,h,a,ax,ay);
    cut[n] = z-upper*h+a*z*(upper-z);
  }
  const std::vector<std::array<long double,5>> reference = GraphReference(shape,family,rule.GetCutFEMQuadratureOrder(),distortion);
  for(unsigned budget : {0U,200U,50000U}) {
    rule.SetSpatialFallback(true,budget);
    const auto start = std::chrono::steady_clock::now();
    Weights(rule,cut,coordinates,weights,1e-8);
    const double ms = std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-start).count();
    const FELevelSetMoments::SpatialFallbackWork work = rule.GetLastSpatialFallbackWork();
    const std::array<long double,5> errors = GraphErrors(rule,shape,weights,reference);
    if(benchmark) {
      std::cout << (shape == TET ? "TET" : "WEDGE") << cut.size() << ' ' << (distorted ? "distorted" : "affine") << ' ' << budget << ' ' << work.axis << ' ' << work.evaluations << ' ' << work.projectedWork << ' ' << work.fixedFibers << ' ' << work.volumePoints << ' ' << ms;
      for(long double error : errors) std::cout << ' ' << error;
      std::cout << '\n';
    }
    Check(work.evaluations <= budget && (work.fixedFibers == 49152 || work.fixedFibers == 0),"spatial fallback respects the adaptive and fixed budgets");
    if(budget == 0) Check(work.usedFixedRule && work.fixedFibers == 49152,"the boundary-crossing graph exercises the fixed rule");
    if(budget == 200 && family == FIRST && !distorted) Check(work.usedFixedRule && work.evaluations < budget && work.projectedWork > budget,"the slice forecast switches before the adaptive cap is exhausted");
    for(long double error : errors) Check(error <= 1e-8L,"spatial graph moment versus independent vertical integration");
    std::vector<double> volume,tangent;
    rule.GetTangentialSurfaceWeightsFromLevelSetData(CutFemLevelSetData(shape,cut),coordinates,volume,tangent,1e-8,1e-8);
    Check(volume == weights[0] && tangent == weights[1] && rule.GetLastSpatialFallbackWork().fixedFibers == 0,"two-weight call reuses completed spatial moments");
    if(budget == 0 && distorted && !benchmark) {
      rule.ClearCache();
      rule.GetTangentialSurfaceWeightsFromNodalGeometry(cut,coordinates,volume,tangent,1e-8,1e-8);
      Check(volume == weights[0] && tangent == weights[1] && rule.GetLastSpatialFallbackWork().fixedFibers == 49152,"a fresh two-weight fallback matches the five-weight call");
      std::vector<std::vector<double>> normals;
      rule.GetNormalSurfaceWeightsFromNodalGeometry(cut,coordinates,volume,normals,1e-8,1e-8);
      Check(volume == weights[0] && std::equal(normals.begin(),normals.end(),weights.begin()+2) && rule.GetLastSpatialFallbackWork().volumePoints == 0,"adding fixed spatial normals retains the completed volume");
    }
  }
}

void CheckFixedSpatialBoundary(GeomElType shape, const femus::basis& basis, CutFemWeight_LS<double,boost::multiprecision::cpp_bin_float_quad>& rule) {
  const std::vector<std::array<long double,3>>& points = CutFemLevelSetData::GetUnitReferenceNodes(shape);
  std::vector<std::vector<double>> coordinates(3,std::vector<double>(basis._nc)), normals, cachedNormals;
  std::vector<double> cut(basis._nc),volume,tangent,cachedVolume;
  for(unsigned n = 0; n < cut.size(); ++n) {
    for(unsigned d = 0; d < 3; ++d) coordinates[d][n] = points[n][d];
    const long double value = 1-points[n][0]-points[n][1]-(shape == TET ? points[n][2] : 0);
    cut[n] = std::abs(value) < 1e-17L ? 0 : value;
  }
  const CutFemLevelSetData field(shape,cut);
  rule.SetSpatialFallback(true,7);
  rule.GetNormalSurfaceWeightsFromLevelSetData(field,coordinates,volume,normals,1e-8,1e-8);
  const FELevelSetMoments::SpatialFallbackWork work = rule.GetLastSpatialFallbackWork();
  Check(work.usedFixedRule && work.evaluations <= 7 && work.fixedFibers == 49152,"bounded normal call falls directly back on a face cut");
  rule.GetTangentialAndNormalSurfaceWeightsFromNodalGeometry(cut,coordinates,cachedVolume,tangent,cachedNormals,1e-8,1e-8);
  Check(cachedVolume == volume && cachedNormals == normals && rule.GetLastSpatialFallbackWork().volumePoints == 0,"adding fixed spatial weights reuses volume and signed normals");
  const bool tet = shape == TET;
  const long double normal = (tet ? 0.25L : 0.5L)/std::sqrt(tet ? 3.0L : 2.0L);
  const std::array<long double,5> expected = {tet ? 1.0L/6 : 0.5L,(tet ? 1 : 2)*normal,-normal,-normal,tet ? -normal : 0};
  for(unsigned d = 0; d < 5; ++d) {
    const std::vector<double>& weights = d == 0 ? volume : (d == 1 ? tangent : normals[d-2]);
    long double value = 0;
    for(unsigned g = 0; g < weights.size(); ++g) value += rule.GetGaussWeightPointer()[g]*weights[g]/(tet ? 1 : 2);
    CheckNear(value,expected[d],1e-12L,"half surface measure on the sloping simplex face");
  }
}

void CheckClosedSpatialCut(GeomElType shape, const femus::basis& basis, CutFemWeight_LS<double,boost::multiprecision::cpp_bin_float_quad>& rule) {
  const std::vector<std::array<long double,3>>& points = CutFemLevelSetData::GetUnitReferenceNodes(shape);
  std::vector<std::vector<double>> coordinates(3,std::vector<double>(basis._nc)), weights;
  std::vector<double> cut(basis._nc);
  const long double radius = 3.0L/128, pi = std::acos(-1.0L), volume = 4*pi*radius*radius*radius/3;
  for(unsigned n = 0; n < cut.size(); ++n) {
    long double value = radius*radius;
    for(unsigned d = 0; d < 3; ++d) { coordinates[d][n] = points[n][d]; value -= (points[n][d]-0.25L)*(points[n][d]-0.25L); }
    cut[n] = value;
  }
  rule.SetSpatialFallback(true,0);
  Weights(rule,cut,coordinates,weights,1e-8);
  Check(rule.GetLastSpatialFallbackWork().fixedFibers == 49152,"the enclosed component exercises all three fixed sweeps");
  for(unsigned d = 0; d < 5; ++d) {
    long double value = 0;
    for(unsigned g = 0; g < weights[d].size(); ++g) value += rule.GetGaussWeightPointer()[g]*weights[d][g]/(shape == TET ? 1 : 2);
    const long double expected = d == 0 ? volume : (d == 1 ? pi*(shape == TET ? 1 : 2) : 0);
    CheckNear(value,expected,d == 0 ? 0.001L*volume : 1e-9L,"enclosed sphere against exact volume and surface moments");
  }
}

}

void TestFixedHexPolicy(unsigned nodes) {
  const FEOrder family = CutFemLevelSetData::NodalFamily(HEX,nodes);
  const std::unique_ptr<femus::basis> basis = MakeBasis(HEX,family);
  CutFemWeight_LS<double,boost::multiprecision::cpp_bin_float_quad> rule(HEX,3,"legendre");
  rule.SetHexFallback(true,0);
  CheckFixedAffineHex(*basis,rule);
  CheckFixedDistortedHex(*basis,rule);
  for(unsigned axis = 0; axis < 3; ++axis) {
    CheckAxisCut(HEX,family,*basis,rule,axis,family != FIRST && axis == 2 ? 2 : axis%2);
    const FELevelSetMoments::HexFallbackWork& work = rule.GetLastHexFallbackWork();
    Check(work.usedFixedRule && work.fixedFibers == 49152 && work.evaluations == 0,"zero adaptive budget takes the fixed HEX rule");
  }
  const std::vector<double> cut = Cut(HEX,family,*basis,0);
  const std::vector<std::vector<double>> geometry = Coordinates(HEX,family,*basis,true);
  const CutFemLevelSetData field(HEX,cut);
  std::vector<double> volume,tangent,otherVolume,otherTangent;
  std::vector<std::vector<double>> normals,otherNormals;
  rule.GetNormalSurfaceWeightsFromNodalGeometry(cut,geometry,volume,normals,1e-8,1e-8);
  rule.GetTangentialAndNormalSurfaceWeightsFromLevelSetData(field,geometry,otherVolume,tangent,otherNormals,1e-8,1e-8);
  Check(volume == otherVolume && normals == otherNormals && rule.GetLastHexFallbackWork().fixedFibers == 49152 && rule.GetLastHexFallbackWork().volumePoints == 0,"fixed signed normals agree across public calls");
  rule.GetTangentialSurfaceWeightsFromNodalGeometry(cut,geometry,otherVolume,otherTangent,1e-8,1e-8);
  Check(volume == otherVolume && tangent == otherTangent && rule.GetLastHexFallbackWork().usedFixedRule && rule.GetLastHexFallbackWork().fixedFibers == 0,"fixed tangential weights reuse the matching completed request");
  rule.SetHexFallback(true,7);
  rule.GetTangentialSurfaceWeightsFromLevelSetData(field,geometry,otherVolume,otherTangent,1e-8,1e-8);
  Check(otherVolume == volume && otherTangent == tangent && rule.GetLastHexFallbackWork().evaluations == 7 && rule.GetLastHexFallbackWork().usedFixedRule,"changed budget invalidates the cache and falls back at the evaluation limit");
  rule.GetNormalSurfaceWeightsFromLevelSetData(field,geometry,otherVolume,otherNormals,1e-8,1e-8);
  Check(otherVolume == volume && otherNormals == normals && rule.GetLastHexFallbackWork().fixedFibers == 49152 && rule.GetLastHexFallbackWork().volumePoints == 0,"adding normals to fixed tangential weights reuses all volume moments");
  rule.SetHexFallback(false);
  rule.GetTangentialSurfaceWeightsFromLevelSetData(field,geometry,otherVolume,otherTangent,1e-8,1e-8);
  Check(!rule.GetLastHexFallbackWork().usedFixedRule && rule.GetLastHexFallbackWork().fixedFibers == 0,"disabling the fallback clears fixed weights");
}

void TestSpatialFallback(GeomElType shape, bool benchmark) {
  CutFemWeight_LS<double,boost::multiprecision::cpp_bin_float_quad> rule(shape,5,"legendre");
  if(benchmark) std::cout << "family map budget axis adaptive forecast fibers volume_points ms volume tangential nx ny nz\n";
  for(FEOrder family : {FIRST,SERENDIPITY,SECOND}) {
    const std::unique_ptr<femus::basis> basis = MakeBasis(shape,family);
    for(bool distorted : {false,true}) CheckBoundedGraph(shape,family,*basis,rule,distorted,benchmark);
    if(benchmark) continue;
    CheckFixedSpatialBoundary(shape,*basis,rule);
    if(family != FIRST) CheckClosedSpatialCut(shape,*basis,rule);
    rule.SetSpatialFallback(true,0);
    for(unsigned axis = 0; axis < 3; ++axis) for(unsigned cut = 0; cut < (family == FIRST ? 2U : 3U); ++cut) CheckAxisCut(shape,family,*basis,rule,axis,cut,false);
    std::vector<std::vector<double>> weights;
    const std::vector<std::vector<double>> coordinates = Coordinates(shape,family,*basis,false);
    for(double sign : {-1.,1.}) {
      Weights(rule,std::vector<double>(basis->_nc,sign),coordinates,weights,1e-8);
      Check(!rule.GetLastSpatialFallbackWork().usedFixedRule && rule.GetLastSpatialFallbackWork().evaluations == 0,"certified spatial phases bypass both quadratures");
    }
  }
}

void TestAxisCuts() {
  unsigned passed = 0, failed = 0;
  for(GeomElType shape : {LINE,TRI,QUAD,TET,WEDGE,HEX}) {
    CutFemWeight_LS<double,boost::multiprecision::cpp_bin_float_quad> rule(shape,5,"legendre");
    for(FEOrder family : {FIRST,SERENDIPITY,SECOND}) {
      if(shape == LINE && family == SERENDIPITY) continue;
      const std::unique_ptr<femus::basis> basis = MakeBasis(shape,family);
      for(unsigned axis = 0; axis < Dimension(shape); ++axis) for(unsigned cut = 0; cut < (family == FIRST ? 2U : 3U); ++cut) {
        try { CheckAxisCut(shape,family,*basis,rule,axis,cut); ++passed; }
        catch(const std::exception& error) {
          ++failed;
          std::cerr << "Axis cut geometry=" << shape << " nodes=" << basis->_nc << " axis=" << axis << " cut=" << cut << " " << error.what() << '\n';
        }
      }
    }
  }
  std::cout << passed << " analytic axis cuts passed, " << failed << " failed.\n";
  if(failed) throw std::runtime_error("Analytic axis cut checks failed.");
}

void TestNodalFamilies(bool benchmark, bool curvedMaps) {
  std::mt19937 random(69829);
  if(!benchmark) { TestFittedRounding(); TestAffineNodeTolerance(); TestDefaultEndpointPanels(); }
  const char* shapes[6] = {"HEX","TET","WEDGE","QUAD","TRI","LINE"};
  if(benchmark) std::cout << "shape cut native_ms elevated_ms speedup\n";
  for(GeomElType shape : {LINE,TRI,QUAD,TET,WEDGE,HEX}) {
    const std::unique_ptr<femus::basis> enriched = MakeBasis(shape,SECOND);
    const unsigned q = 5;
    CutFemWeight_LS<double,boost::multiprecision::cpp_bin_float_quad> native(shape,q,"legendre"), reference(shape,q,"legendre");
    if(!benchmark && (shape == TRI || shape == TET)) CheckSimplexCut(shape,native);
    for(FEOrder family : {FIRST,SERENDIPITY,SECOND}) {
      if(shape == LINE && family == SERENDIPITY) continue;
      const std::unique_ptr<femus::basis> basis = MakeBasis(shape,family);
      if(!benchmark) { TestSpace(shape,family,*basis,random); CheckUnitDomain(shape,family,native); CheckMetricCache(shape,family,*basis); }
      for(unsigned cut = 0; cut < 3; ++cut) {
        const std::vector<double> nodal = Cut(shape,family,*basis,cut), elevated = Prolong(*basis,nodal,shape,*enriched);
        const FEOrder coordinateFamily = benchmark ? SECOND : (cut == 0 ? FIRST : (cut == 1 ? SERENDIPITY : SECOND));
        const std::unique_ptr<femus::basis> mapping = MakeBasis(shape,coordinateFamily);
        const std::vector<std::vector<double>> coords = Coordinates(shape,coordinateFamily,*mapping,curvedMaps || (!benchmark && cut != 0));
        std::vector<std::vector<double>> upper = coords, actual, expected;
        for(std::vector<double>& component : upper) component = Prolong(*mapping,component,shape,*enriched);
        const unsigned long long warnings = FELevelSetMoments::QuadratureWarningCount();
        const unsigned repeats = benchmark ? 7 : 1;
        std::vector<long double> lowerTimes, higherTimes;
        for(unsigned r = 0; r < repeats; ++r) {
          if(r%2 == 0) { lowerTimes.push_back(TimeWeights(native,nodal,coords,r,actual)); higherTimes.push_back(TimeWeights(reference,elevated,upper,r,expected)); }
          else { higherTimes.push_back(TimeWeights(reference,elevated,upper,r,expected)); lowerTimes.push_back(TimeWeights(native,nodal,coords,r,actual)); }
          CompareMoments(native,shape,actual,expected);
        }
        if(!benchmark && cut == 1 && (shape == TET || shape == TRI)) {
          native.SetIntegrationDirection(shape == TET ? 1 : 3);
          Weights(native,nodal,coords,actual);
          CompareMoments(native,shape,actual,expected);
          native.SetIntegrationDirection(0);
        }
        Check(warnings == FELevelSetMoments::QuadratureWarningCount(),"quadrature accuracy on native family");
        if(benchmark) {
          std::sort(lowerTimes.begin(),lowerTimes.end());
          std::sort(higherTimes.begin(),higherTimes.end());
          const long double lower = lowerTimes[repeats/2], higher = higherTimes[repeats/2];
          std::cout << shapes[shape] << nodal.size() << ' ' << cut << ' ' << std::setprecision(5) << lower << ' ' << higher << ' ' << higher/lower << '\n';
        }
      }
    }
  }
  if(!benchmark) std::cout << "Native FEMuS family checks passed.\n";
}

std::vector<double> EnrichHexCut(const std::vector<double>& nodal) {
  static const femus::HexBiquadratic enriched;
  static const femus::HexLinear linear;
  static const femus::HexQuadratic quadratic;
  if(nodal.size() == 8) return Prolong(linear,nodal,HEX,enriched);
  if(nodal.size() == 20) return Prolong(quadratic,nodal,HEX,enriched);
  return nodal;
}
