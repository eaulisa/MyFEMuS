#ifndef FEMUS_PREPARED_MOMENTS_HPP
#define FEMUS_PREPARED_MOMENTS_HPP

#include "CutFemLevelSetData.hpp"
#include "UnitElementMoments.hpp"
#include "Hex27DirectionSelection.hpp"
#include "EndpointSimplexChart.hpp"
#include "SurfaceEndpointIntegration.hpp"

namespace FELevelSetMoments {

inline void IntegrateLine(const CutFemLevelSetData& data, unsigned degree, bool referenceSurface, bool inverseSurface, std::vector<long double>& values, std::vector<long double>& errors, bool computePositive = true) {
  const CutFemLevelSetData::LineAnalysis& analysis = data.GetLineAnalysis();
  if(analysis.identicallyZero) throw std::domain_error("The delta of an identically zero LINE field is undefined.");
  const unsigned count = degree+1;
  values.assign(2*count,0);
  errors.assign(2*count,0);
  if(computePositive) for(unsigned interval = 0; interval < analysis.positiveIntervalCount; ++interval) {
    const long double left = analysis.positiveIntervals[interval][0], right = analysis.positiveIntervals[interval][1];
    long double rightPower = 1, geometric = 0;
    for(unsigned power = 0; power <= degree; ++power) { geometric = rightPower+left*geometric; values[power] += (right-left)*geometric/(power+1); rightPower *= right; }
  }
  const std::array<std::array<long double,3>,3> identity = {{{1,0,0},{0,1,0},{0,0,1}}};
  for(unsigned n = 0; n < analysis.rootCount; ++n) {
    const CutFemLevelSetData::LineRoot& root = analysis.roots[n];
    const long double factor = root.boundary == 0 ? 1.0L : 0.5L;
    const long double weight = factor*(inverseSurface ? data.GetLineTangentialSurfaceFactorFromCofactor(root,identity) : (referenceSurface ? data.GetLineReferenceSurfaceFactor(root) : data.GetLineDeltaFactor(root)));
    const long double unit = root.coordinate;
    long double power = 1;
    for(unsigned k = 0; k <= degree; ++k) { values[count+k] += weight*power; power *= unit; }
  }
  for(unsigned n = 0; n < values.size(); ++n) errors[n] = 128*std::numeric_limits<long double>::epsilon()*std::abs(values[n]);
}

struct PreparedMomentWorkspace {
  PreparedPlane plane;
  SurfaceEndpointData surface;
  EndpointProjection projection;
  PreparedStatistics statistics;
  CutFemLevelSetData chart;
  std::vector<double> chartNodes;
  std::vector<double> metricNodes;
  std::vector<double> simplexNodes;
  std::vector<long double> simplexPositive, simplexDelta;
  std::vector<std::vector<double>> metricGeometry;
  GeomElType metricShape = LINE;
  bool affineGeometry = false;
  std::array<long double,9> constantCofactor = {};
  PhysicalSurfaceMetric constantMetric;
  std::array<std::vector<std::vector<long double>>,4> planarCofactor;
  std::array<std::vector<long double>,9> spatialCofactor;
  std::vector<std::vector<long double>> metric;
  std::vector<std::vector<long double>> chartMetric;
  std::vector<std::vector<long double>> referenceMetric;
  std::vector<std::vector<std::vector<long double>>> policy;
  unsigned metricDegree = 0;
  unsigned chartMetricDegree = 0;
  unsigned long long metricRevision = 0;
  unsigned long long chartMetricRevision = 0;
};

inline unsigned PolynomialIndex(unsigned dimension, unsigned degree, unsigned i, unsigned j = 0, unsigned k = 0) { return dimension == 1 ? i : (dimension == 2 ? (degree+1)*i+j : ((degree+1)*i+j)*(degree+1)+k); }

inline void TrimMetric(unsigned dimension, std::vector<std::vector<long double>>& metric, unsigned& degree) {
  unsigned maximum = 0;
  for(const std::vector<long double>& component : metric) for(unsigned n = 0; n < component.size(); ++n) if(component[n] != 0) { unsigned index = n; for(unsigned axis = 0; axis < dimension; ++axis) { maximum = std::max(maximum,index%(degree+1)); index /= degree+1; } }
  if(maximum == degree) return;
  unsigned size = 1;
  for(unsigned axis = 0; axis < dimension; ++axis) size *= maximum+1;
  for(std::vector<long double>& component : metric) {
    std::vector<long double> trimmed(size);
    for(unsigned i = 0; i <= maximum; ++i) for(unsigned j = 0; j <= (dimension > 1 ? maximum : 0U); ++j) for(unsigned k = 0; k <= (dimension > 2 ? maximum : 0U); ++k) trimmed[PolynomialIndex(dimension,maximum,i,j,k)] = component[PolynomialIndex(dimension,degree,i,j,k)];
    component.swap(trimmed);
  }
  degree = maximum;
}

inline bool AffineSurfaceCofactor(GeomElType shape, const std::vector<std::vector<double>>& geometry, std::array<long double,9>& cofactor) {
  const unsigned dimension = geometry.size();
  const std::array<unsigned,3> vertices = {1,shape == QUAD || shape == HEX ? 3U : 2U,shape == HEX ? 4U : 3U};
  const std::vector<std::array<long double,3>>& nodes = CutFemLevelSetData::GetUnitReferenceNodes(shape);
  std::array<std::array<long double,3>,3> jacobian = {};
  for(unsigned p = 0; p < dimension; ++p) for(unsigned d = 0; d < dimension; ++d) jacobian[p][d] = static_cast<long double>(geometry[p][vertices[d]])-geometry[p][0];
  if(dimension == 1) cofactor = {1};
  else if(dimension == 2) cofactor = {jacobian[1][1],-jacobian[1][0],-jacobian[0][1],jacobian[0][0],0,0,0,0,0};
  else {
    for(unsigned physical = 0; physical < 3; ++physical) for(unsigned reference = 0; reference < 3; ++reference) {
      const unsigned p = (physical+1)%3, q = (physical+2)%3, r = (reference+1)%3, t = (reference+2)%3;
      cofactor[3*physical+reference] = std::fma(-jacobian[p][t],jacobian[q][r],jacobian[p][r]*jacobian[q][t]);
    }
  }
  long double determinant = 0;
  for(unsigned p = 0; p < dimension; ++p) determinant += jacobian[p][0]*cofactor[dimension*p];
  if(!std::isfinite(determinant)) return false;
  // Bound the nodal displacement in unit coordinates using adj(J) times the physical residual.
  const long double tolerance = 1.e-12L*std::abs(determinant);
  for(unsigned n = 2; n < geometry[0].size(); ++n) {
    if((dimension >= 2 && n == vertices[1]) || (dimension == 3 && n == vertices[2])) continue;
    std::array<long double,3> residual = {};
    for(unsigned p = 0; p < dimension; ++p) {
      residual[p] = static_cast<long double>(geometry[p][n])-geometry[p][0];
      for(unsigned d = 0; d < dimension; ++d) residual[p] -= jacobian[p][d]*nodes[n][d];
    }
    if(determinant == 0 && residual != std::array<long double,3>{}) return false;
    for(unsigned d = 0; d < dimension; ++d) {
      long double displacement = 0;
      for(unsigned p = 0; p < dimension; ++p) displacement += cofactor[dimension*p+d]*residual[p];
      if(!(std::abs(displacement) <= tolerance)) return false;
    }
  }
  return true;
}

inline void PrepareGeometry(const CutFemLevelSetData& data, const std::vector<std::vector<double>>& geometry, PreparedMomentWorkspace& workspace) {
  if(!workspace.metricGeometry.empty() && workspace.metricShape == data.GetGeometry() && workspace.metricGeometry == geometry) return;
  const unsigned dimension = data.GetDimension(), count = geometry.empty() ? 0U : geometry.front().size();
  CutFemLevelSetData::NodalFamily(data.GetGeometry(),count);
  ValidateSurfaceGeometryCoordinates(geometry,dimension,count);
  std::array<long double,9> cofactor = {};
  const bool affine = AffineSurfaceCofactor(data.GetGeometry(),geometry,cofactor);
  if(affine || dimension == 1) workspace.constantCofactor = cofactor;
  else {
    std::vector<std::vector<long double>> coordinates(dimension);
    std::vector<long double> centered(count);
    for(unsigned p = 0; p < dimension; ++p) {
      for(unsigned n = 0; n < count; ++n) centered[n] = static_cast<long double>(geometry[p][n])-geometry[p][0];
      CutFemLevelSetData::ExpandNodalPolynomial(data.GetGeometry(),centered,coordinates[p]);
    }
    if(dimension == 3) SurfaceCofactor3D(coordinates,1,workspace.spatialCofactor);
    else {
      std::vector<std::vector<std::vector<long double>>> planar(2,std::vector<std::vector<long double>>(3,std::vector<long double>(3)));
      for(unsigned component = 0; component < 2; ++component) for(unsigned i = 0; i < 3; ++i) std::copy_n(coordinates[component].begin()+3*i,3,planar[component][i].begin());
      SurfaceCofactor2D(planar,1,1,workspace.planarCofactor);
    }
  }
  workspace.affineGeometry = affine;
  workspace.metricShape = data.GetGeometry();
  workspace.metricGeometry = geometry;
  workspace.metricNodes.clear();
  ++workspace.statistics.geometryPreparations;
  if(affine) ++workspace.statistics.affineGeometryPreparations;
}

inline void PrepareMetric(const CutFemLevelSetData& data, const std::vector<std::vector<double>>& geometry, PreparedMomentWorkspace& workspace, bool prepareAffinePolynomial = true) {
  PrepareGeometry(data,geometry,workspace);
  if(workspace.affineGeometry && !prepareAffinePolynomial) return;
  if(!data.GetNodalValues().empty() && workspace.metricNodes == data.GetNodalValues() && !workspace.metric.empty()) return;
  const unsigned dimension = data.GetDimension();
  if(dimension == 1) {
    workspace.metricDegree = 2;
    workspace.metric.assign(1,data.GetDerivativeCoefficients(0));
  }
  else if(workspace.affineGeometry) {
    workspace.metricDegree = 2;
    workspace.metric.resize(dimension);
    for(unsigned physical = 0; physical < dimension; ++physical) {
      std::vector<long double>& result = workspace.metric[physical];
      result.assign(dimension == 2 ? 9 : 27,0);
      for(unsigned column = 0; column < dimension; ++column) {
        const unsigned reference = dimension == 2 && physical == 1 ? 1-column : column;
        const long double factor = workspace.constantCofactor[dimension*physical+reference];
        if(factor == 0) continue;
        const std::vector<long double>& gradient = data.GetDerivativeCoefficients(reference);
        for(unsigned n = 0; n < result.size(); ++n) if(gradient[n] != 0) result[n] = std::fma(factor,gradient[n],result[n]);
      }
    }
  }
  else if(dimension == 2) {
    std::vector<std::vector<std::vector<long double>>> g(2,std::vector<std::vector<long double>>(3,std::vector<long double>(3)));
    for(unsigned component = 0; component < 2; ++component) for(unsigned i = 0; i < 3; ++i) std::copy_n(data.GetDerivativeCoefficients(component).begin()+3*i,3,g[component][i].begin());
    ApplySurfaceCofactor2D(g,workspace.planarCofactor);
    workspace.metricDegree = g[0].size()-1;
    workspace.metric.assign(2,std::vector<long double>((workspace.metricDegree+1)*(workspace.metricDegree+1)));
    for(unsigned component = 0; component < 2; ++component) for(unsigned i = 0; i <= workspace.metricDegree; ++i) std::copy(g[component][i].begin(),g[component][i].end(),workspace.metric[component].begin()+(workspace.metricDegree+1)*i);
  }
  else {
    workspace.metric.resize(3);
    for(unsigned component = 0; component < 3; ++component) workspace.metric[component] = data.GetDerivativeCoefficients(component);
    ApplySurfaceCofactor3D(workspace.metric,workspace.spatialCofactor);
    workspace.metricDegree = SurfacePolynomialCubeSize(workspace.metric[0].size())-1;
  }
  TrimMetric(dimension,workspace.metric,workspace.metricDegree);
  if(workspace.metricDegree == 0) {
    workspace.constantMetric = {};
    for(unsigned axis = 0; axis < dimension; ++axis) {
      const long double value = workspace.metric[axis][0];
      workspace.constantMetric.gradient[axis] = value;
      workspace.constantMetric.norm = axis == 0 ? std::abs(value) : std::hypot(workspace.constantMetric.norm,value);
    }
  }
  workspace.metricNodes = data.GetNodalValues();
  ++workspace.metricRevision;
}

// Repeated vertex values give barycentric monomial moments of an affine simplex cut by the positive B-spline recurrence.
inline void AffineSimplexMoment(const std::array<unsigned,3>& power, const std::vector<double>& vertices, unsigned dimension, const std::array<unsigned,4>& order, std::vector<long double>& knots, std::vector<long double>& positive, std::vector<long double>& density, long double& h, long double& delta) {
  unsigned count = 0;
  long double measure = 1;
  for(unsigned vertex = 0; vertex <= dimension; ++vertex) {
    const unsigned original = order[vertex], exponent = original == 0 ? 0 : power[original-1];
    for(unsigned copy = 0; copy <= exponent; ++copy) {
      knots[count] = vertices[original];
      positive[count] = knots[count] > 0 ? 1 : 0;
      density[count] = 0;
      if(count != 0) measure /= count;
      if(copy != 0) measure *= copy;
      ++count;
    }
  }
  for(unsigned span = 1; span < count; ++span) for(unsigned i = 0; i+span < count; ++i) {
    if(knots[i] > 0 || knots[i+span] < 0) { positive[i] = knots[i] > 0 ? 1 : 0; density[i] = 0; continue; }
    const long double width = knots[i+span]-knots[i], left = -knots[i]/width, right = knots[i+span]/width;
    positive[i] = left*positive[i]+right*positive[i+1];
    density[i] = span == 1 ? 1/width : (left*density[i]+right*density[i+1])*span/(span-1);
  }
  h = measure*positive[0];
  delta = measure*density[0];
}

inline bool AffineSimplexMoments(const CutFemLevelSetData& data, unsigned degree, const std::vector<std::vector<double>>* coordinates, bool surface, bool inverse, int normal, double absolute, double relative, PreparedMomentWorkspace& workspace, std::vector<long double>& h, std::vector<long double>& d) {
  const unsigned dim = data.GetDimension();
  const std::vector<double>& nodes = data.GetNodalValues();
  if(data.GetGeometry() != TET && data.GetGeometry() != TRI) return false;
  for(unsigned v = 0; v <= dim; ++v) if(nodes[v] == 0) return false;
  const std::vector<long double>& power = data.GetPowerCoefficients();
  for(unsigned n = 1; n < power.size(); ++n) if(n != 1 && n != 3 && n != 9 && power[n] != 0) return false;
  long double factor = 1;
  if(surface) {
    PhysicalSurfaceMetric metric;
    if(coordinates != nullptr) {
      PrepareMetric(data,*coordinates,workspace);
      if(workspace.metricDegree != 0) return false;
      metric = workspace.constantMetric;
    }
    else for(unsigned axis = 0; axis < dim; ++axis) { metric.gradient[axis] = data.GetDerivativeCoefficients(axis)[0]; metric.norm = std::hypot(metric.norm,metric.gradient[axis]); }
    if(!(metric.norm > 0) || !std::isfinite(metric.norm)) return false;
    factor = metric.Factor(inverse,normal);
  }
  const unsigned count = dim == 3 ? (degree+1)*(degree+2)*(degree+3)/6 : (degree+1)*(degree+2)/2;
  if(workspace.simplexPositive.size() != count || workspace.simplexNodes != nodes) {
    std::array<unsigned,4> order = {0,1,2,3};
    for(unsigned a = 0; a < dim; ++a) for(unsigned b = a+1; b <= dim; ++b) if(nodes[order[b]] < nodes[order[a]]) std::swap(order[a],order[b]);
    std::vector<long double> knots(degree+dim+1), positive(knots.size()), density(knots.size());
    workspace.simplexPositive.resize(count);
    workspace.simplexDelta.resize(count);
    for(unsigned i = 0; i <= degree; ++i) for(unsigned j = 0; i+j <= degree; ++j) for(unsigned k = 0; k <= (dim == 3 ? degree-i-j : 0); ++k) {
      const unsigned n = UnitMomentIndex(dim,i,j,k);
      AffineSimplexMoment({i,j,k},nodes,dim,order,knots,positive,density,workspace.simplexPositive[n],workspace.simplexDelta[n]);
    }
    workspace.simplexNodes = nodes;
  }
  const long double rounding = 64*(degree+dim+1)*(degree+dim+1)*std::numeric_limits<long double>::epsilon();
  h = workspace.simplexPositive;
  d.resize(count);
  for(unsigned n = 0; n < count; ++n) {
    d[n] = factor*workspace.simplexDelta[n];
    if(!std::isfinite(d[n]) || rounding*std::abs(d[n]) > absolute+relative*std::abs(d[n]) || rounding*h[n] > absolute+relative*h[n]) return false;
  }
  return true;
}

inline void PlanarPolicy(const CutFemLevelSetData& data, const std::vector<std::vector<long double>>* metric, unsigned degree, std::vector<std::vector<std::vector<long double>>>& output) {
  const unsigned components = metric == nullptr ? data.GetRootDimension() : metric->size();
  if(metric == nullptr) degree = 2;
  output.resize(components);
  for(unsigned component = 0; component < components; ++component) {
    const std::vector<long double>& source = metric == nullptr ? data.GetRootDerivativeCoefficients(component) : (*metric)[component];
    output[component].resize(degree+1);
    for(unsigned i = 0; i <= degree; ++i) { output[component][i].resize(degree+1); for(unsigned j = 0; j <= degree; ++j) output[component][i][j] = source[(degree+1)*i+j]; }
  }
}

inline void IntegratePlanar(const CutFemLevelSetData& source, unsigned degree, double absolute, double relative, bool referenceSurface, const std::vector<std::vector<double>>* geometry, unsigned direction, unsigned validation, const OuterQuadratureRules& rules, bool inverseSurface, int normalComponent, bool computePositive, PreparedMomentWorkspace& workspace, std::vector<long double>& values, std::vector<long double>& errors) {
  const CutFemLevelSetData* field = &source;
  const bool barycentric = source.GetGeometry() == TRI && direction == 3;
  if(barycentric) { if(!workspace.chart.IsInitialized() || source.GetNodalValues().empty() || workspace.chartNodes != source.GetNodalValues()) { source.PermuteSimplexVertices({1,0,2,3},workspace.chart); workspace.chartNodes = source.GetNodalValues(); workspace.chartMetricRevision = 0; } field = &workspace.chart; }
  const long double normalization = source.GetNormalizationScale();
  const std::vector<std::vector<long double>>* metric = nullptr;
  unsigned metricDegree = 0;
  if(geometry != nullptr) {
    PrepareMetric(source,*geometry,workspace);
    metric = &workspace.metric;
    metricDegree = workspace.metricDegree;
    if(barycentric) { if(workspace.chartMetricRevision != workspace.metricRevision) { field->TransformParentComponents(metricDegree,*metric,workspace.chartMetricDegree,workspace.chartMetric); TrimMetric(field->GetDimension(),workspace.chartMetric,workspace.chartMetricDegree); workspace.chartMetricRevision = workspace.metricRevision; } metric = &workspace.chartMetric; metricDegree = workspace.chartMetricDegree; }
  }
  workspace.plane.Bind(*field,normalization,referenceSurface,inverseSurface,normalComponent,metric,metricDegree,&workspace.statistics,metric != nullptr && metricDegree == 0 && workspace.metricDegree == 0 ? &workspace.constantMetric : nullptr);
  if(validation == 2 && referenceSurface) PlanarPolicy(*field,metric,metricDegree,workspace.policy);
  const unsigned count = (degree+1)*(degree+2)/2;
  std::vector<unsigned char> requested(2*count,1);
  if(!computePositive) std::fill(requested.begin(),requested.begin()+count,0);
  const std::array<long double,5> parent = {0,1,0,1,1};
  const std::vector<unsigned> boundary = workspace.plane.Boundaries();
  const long double volume = 1, amplification = barycentric ? ReferencePower(3,degree) : 1;
  std::vector<long double> moments, momentErrors;
  unsigned evaluations = 0, accepted = 0, selected = 0;
  const std::vector<std::vector<long double>> coefficient = PlanarCoefficients(*field,normalization);
  PlanarEndpointIntegration::Integrate(coefficient,degree,source.GetGeometry() == TRI,true,absolute*volume/amplification,absolute*normalization*volume/amplification,relative/amplification,28,200000,moments,momentErrors,evaluations,accepted,selected,nullptr,&parent,&requested,barycentric ? 1U : direction,false,&boundary,rules,inverseSurface,normalComponent,&workspace.plane);
  if(validation == 2) PlanarEndpointIntegration::Compare(coefficient,degree,source.GetGeometry() == TRI,true,absolute*volume/amplification,absolute*normalization*volume/amplification,relative/amplification,28,200000,moments,momentErrors,evaluations,accepted,selected,referenceSurface ? &workspace.policy : nullptr,&parent,false,&boundary,rules,inverseSurface,normalComponent,&workspace.plane);
  if(barycentric) { std::vector<long double> original, originalErrors; EndpointSimplexChart::RestoreTriangle(degree,moments,momentErrors,original,originalErrors); moments.swap(original); momentErrors.swap(originalErrors); }
  values.resize(2*count);
  errors.resize(2*count);
  for(unsigned i = 0; i <= degree; ++i) for(unsigned j = 0; j <= degree-i; ++j) {
    const unsigned original = ReferenceMomentIndex2D(degree,i,j), target = UnitMomentIndex(2,i,j);
    values[target] = moments[original];
    values[count+target] = moments[count+original]/normalization;
    errors[target] = momentErrors[original];
    errors[count+target] = momentErrors[count+original]/normalization;
  }
}

inline void IntegrateSpatial(const CutFemLevelSetData& source, unsigned degree, double absolute, double relative, bool referenceSurface, const std::vector<std::vector<double>>* geometry, unsigned direction, unsigned validation, const OuterQuadratureRules& rules, bool inverseSurface, int normalComponent, bool computePositive, PreparedMomentWorkspace& workspace, std::vector<long double>& values, std::vector<long double>& errors, SharedSurfaceSlices* shared = nullptr) {
  const CutFemLevelSetData* field = &source;
  const bool barycentric = source.GetGeometry() == TET && direction == 1;
  if(barycentric) { if(!workspace.chart.IsInitialized() || source.GetNodalValues().empty() || workspace.chartNodes != source.GetNodalValues()) { source.PermuteSimplexVertices({1,0,2,3},workspace.chart); workspace.chartNodes = source.GetNodalValues(); workspace.chartMetricRevision = 0; } field = &workspace.chart; }
  const long double normalization = field->GetNormalizationScale();
  const std::vector<std::vector<long double>>* metric = nullptr;
  unsigned metricDegree = 0;
  if(geometry != nullptr) {
    PrepareMetric(source,*geometry,workspace);
    metric = &workspace.metric;
    metricDegree = workspace.metricDegree;
    if(barycentric) { if(workspace.chartMetricRevision != workspace.metricRevision) { field->TransformParentComponents(metricDegree,*metric,workspace.chartMetricDegree,workspace.chartMetric); TrimMetric(field->GetDimension(),workspace.chartMetric,workspace.chartMetricDegree); workspace.chartMetricRevision = workspace.metricRevision; } metric = &workspace.chartMetric; metricDegree = workspace.chartMetricDegree; }
  }
  if(referenceSurface && geometry == nullptr && source.GetGeometry() == WEDGE) {
    workspace.referenceMetric.resize(3);
    for(unsigned component = 0; component < 3; ++component) workspace.referenceMetric[component] = field->GetRootDerivativeCoefficients(component);
    for(long double& value : workspace.referenceMetric[2]) value *= 0.5L;
    metric = &workspace.referenceMetric;
    metricDegree = 2;
  }
  SurfaceEndpointData& data = workspace.surface;
  data.prepared = field;
  data.physicalMetric = metric;
  data.metricDegree = metricDegree;
  data.constantMetric = geometry != nullptr && metricDegree == 0 && workspace.metricDegree == 0 ? &workspace.constantMetric : nullptr;
  data.metricRevision = workspace.metricRevision;
  data.referenceSurface = referenceSurface;
  data.normalization = normalization;
  data.statistics = &workspace.statistics;
  workspace.projection.Bind(*field);
  data.projection = &workspace.projection;
  data.degree = degree;
  data.evaluations = data.accepted = 0;
  data.graphAxis = data.preferredInner = data.preferredOuter = 3;
  data.innerCounts.fill(0);
  data.outerCounts.fill(0);
  data.retainUncertified = false;
  data.wedge = source.GetGeometry() == WEDGE;
  data.computePositive = computePositive;
  data.computeDelta = true;
  data.inverseSurface = inverseSurface;
  data.normalComponent = normalComponent;
  data.quadratureRules = rules;
  data.zeroFaces.resize(field->GetBoundaryCount());
  for(unsigned side = 0; side < data.zeroFaces.size(); ++side) data.zeroFaces[side] = field->IsZeroOnBoundary(side);
  if(direction != 0) { if(source.GetGeometry() == TET) data.preferredOuter = direction == 1 ? 0U : direction-2; else { unsigned middle; Hex27SelectedAxes(direction,data.preferredInner,middle,data.preferredOuter); } }
  const long double measure = 1, amplification = barycentric ? ReferencePower(4,degree) : 1;
  const long double positiveScale = normalComponent >= 0 ? source.GetUnitToReferenceMeasureScale() : 1;
  data.absoluteH = absolute*measure/(amplification*positiveScale*positiveScale);
  data.absoluteD = absolute*normalization*measure/amplification;
  data.relative = relative/amplification;
  std::vector<long double> moments, momentErrors;
  SurfaceEndpointIntegration::Integrate(data,source.GetGeometry() == TET,moments,momentErrors,shared);
  if(validation == 2) SurfaceEndpointIntegration::Compare(data,source.GetGeometry() == TET,moments,momentErrors,shared);
  if(barycentric) { std::vector<long double> original, originalErrors; EndpointSimplexChart::RestoreTetrahedron(degree,moments,momentErrors,original,originalErrors); moments.swap(original); momentErrors.swap(originalErrors); }
  const unsigned count = moments.size()/2;
  for(unsigned n = count; n < moments.size(); ++n) {
    moments[n] /= normalization;
    momentErrors[n] /= normalization;
  }
  values.swap(moments);
  errors.swap(momentErrors);
}

}


#endif
