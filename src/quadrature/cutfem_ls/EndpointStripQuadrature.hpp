#ifndef FEMUS_PREPARED_ENDPOINT_STRIP_QUADRATURE_HPP
#define FEMUS_PREPARED_ENDPOINT_STRIP_QUADRATURE_HPP

#include "LineIntegration.hpp"
#include <boost/math/quadrature/gauss_kronrod.hpp>

namespace FELevelSetMoments {

struct EndpointStripStatistics {
  unsigned long long stripSamples = 0;
  unsigned long long attempts = 0;
  unsigned long long completed = 0;
  unsigned long long rejected = 0;
  unsigned long long classifications = 0;
  unsigned long long bulkSamples = 0;
  unsigned long long inactiveComponents = 0;
  unsigned long long geometryBuilds = 0;
  unsigned long long geometryHits = 0;
  unsigned directions[2] = {0,0};
  std::string failure;
};

struct EndpointStripInterval {
  long double left = 0;
  long double right = 1;
  bool leftTangent = false;
  bool rightTangent = false;
  int mapping = 0;
  long double endpoint = 0;
  long double delta = 0;
  long double discriminantConstant = 0;
  std::vector<long double> reducedDiscriminant;
  std::vector<int> signs;
  std::vector<int> boundary;
  std::vector<long double> positive;
  long double phase = 0;
};

struct EndpointStripDirection {
  const PreparedPlane* prepared = nullptr;
  std::vector<std::vector<long double>> coefficient;
  std::vector<std::vector<long double>> field;
  std::vector<std::vector<std::vector<long double>>> gradient;
  std::vector<std::vector<std::vector<long double>>> coordinates;
  std::vector<std::vector<double>> inverseJacobian;
  long double metricScale = 1;
  std::vector<EndpointStripInterval> intervals;
  bool lowerZero = false;
  bool upperZero = false;
  bool fullBoundaryDelta = false;
  bool inverseSurface = false;
  int normalComponent = -1;
  unsigned triangle = 0;
  std::array<long double,5> parent = {0,1,0,1,1};
  std::vector<unsigned char> requested;
  unsigned order = 1;
  long double score = std::numeric_limits<long double>::infinity();
};

struct CurveFiberRoots {
  std::array<long double,2> roots;
  long double derivative;
  long double surfaceRatio;
};

struct PhysicalCurveFiber {
  CurveFiberRoots geometry;
  std::array<PhysicalSurfaceMetric,2> metric;
};

struct CurveStripSamples {
  std::map<long double,PhysicalCurveFiber> fibers;
  SharedSurfacePanel panel;
};

struct EndpointStripGeometry {
  std::array<EndpointStripDirection,2> directions;
  std::array<std::vector<std::array<CurveStripSamples,2>>,2> strips;
  bool ready = false;
};

struct EndpointCurveContext {
  CurveStripSamples* samples = nullptr;
  const EndpointStripDirection* data = nullptr;
  EndpointStripInterval interval;
  unsigned degree = 0;
  unsigned* evaluations = nullptr;
};

class EndpointStripQuadrature {
public:
  // Integrates the exact curve with selective quadrature after quadratic endpoint maps.
  static EndpointStripStatistics& Statistics() { static thread_local EndpointStripStatistics statistics; return statistics; }

  static unsigned& PreferredDirection() { static thread_local unsigned direction = 0; return direction; }

  static bool IsGraph(const std::vector<std::vector<long double>>& coefficient, bool triangle) {
    for(unsigned direction = 0; direction < (triangle ? 3U : 2U); ++direction) {
      std::vector<std::vector<long double>> derivative(3,std::vector<long double>(3,0));
      for(unsigned i = 0; i < 3; ++i) for(unsigned j = 0; j < 3; ++j) { if(i != 0 && direction != 1) derivative[i-1U][j] += i*coefficient[i][j]; if(j != 0 && direction != 0) derivative[i][j-1U] += j*coefficient[i][j]; }
      long double minimum = std::numeric_limits<long double>::infinity();
      long double maximum = -minimum;
      if(triangle) {
        unsigned degree = 0;
        for(unsigned i = 0; i < 3; ++i) for(unsigned j = 0; j < 3; ++j) if(derivative[i][j] != 0) degree = std::max(degree,i+j);
        for(unsigned i = 0; i <= degree; ++i) for(unsigned j = 0; j <= degree-i; ++j) {
          long double value = 0;
          for(unsigned a = 0; a <= i && a < 3; ++a) for(unsigned b = 0; b <= j && b < 3; ++b) { long double multiplier = 1; for(unsigned n = 0; n < a; ++n) multiplier *= static_cast<long double>(i-n)/(degree-n); for(unsigned n = 0; n < b; ++n) multiplier *= static_cast<long double>(j-n)/(degree-a-n); value += multiplier*derivative[a][b]; }
          minimum = std::min(minimum,value); maximum = std::max(maximum,value);
        }
      }
      else {
        long double bernstein[3][3];
        LineSliceUtilities::CanonicalBernstein(derivative,bernstein);
        for(unsigned i = 0; i < 3; ++i) for(unsigned j = 0; j < 3; ++j) { minimum = std::min(minimum,bernstein[i][j]); maximum = std::max(maximum,bernstein[i][j]); }
      }
      const long double padding = 4096*std::numeric_limits<long double>::epsilon()*std::max(1.0L,std::max(std::abs(minimum),std::abs(maximum)));
      if((minimum >= -padding && maximum > padding) || (maximum <= padding && minimum < -padding)) return true;
    }
    return false;
  }

  static bool Try(const std::vector<std::vector<long double>>& coefficient, unsigned degree, bool triangle, bool computeDelta, long double absoluteH, long double absoluteD, long double relative, unsigned maximumDepth, unsigned maximumEvaluations, std::vector<long double>& values, std::vector<long double>& errors, unsigned& evaluations, unsigned& accepted, unsigned& selected, const std::vector<std::vector<std::vector<long double>>>* gradient = nullptr, long double metricScale = 1, const std::vector<std::vector<std::vector<long double>>>* coordinates = nullptr, const std::vector<std::vector<double>>* inverseJacobian = nullptr, const std::array<long double,5>* parent = nullptr, const std::vector<unsigned char>* requested = nullptr, unsigned requestedDirection = 0, bool fullBoundaryDelta = false, const OuterQuadratureRules& rules = OuterQuadratureRules(), bool inverseSurface = false, int normalComponent = -1, const PreparedPlane* prepared = nullptr, bool parentChecksError = false) {
    QuadratureWarningScope warningScope("Endpoint curve integration");
    rules.Validate();
    if(requestedDirection > 2) throw std::invalid_argument("Invalid endpoint direction.");
    ++Statistics().attempts;
    static thread_local std::vector<std::vector<long double>> cachedCoefficient;
    static thread_local bool cachedTriangle = false;
    static thread_local std::vector<double> cachedNodes;
    static thread_local std::array<EndpointStripDirection,2> cachedDirections;
    EndpointStripGeometry* shared = prepared == nullptr ? nullptr : prepared->endpoints;
    std::array<EndpointStripDirection,2>& geometry = shared == nullptr ? cachedDirections : shared->directions;
    if(shared != nullptr ? !shared->ready : (cachedCoefficient != coefficient || cachedTriangle != triangle || prepared == nullptr || cachedNodes != prepared->data->GetNodalValues() || prepared->data->GetNodalValues().empty())) {
      for(unsigned d = 0; d < 2; ++d) {
        geometry[d] = EndpointStripDirection();
        try { BuildDirection(coefficient,triangle,d+1U,nullptr,geometry[d],prepared); geometry[d].prepared = nullptr; }
        catch(const std::runtime_error& error) { geometry[d].score = std::numeric_limits<long double>::infinity(); Statistics().failure = error.what(); }
      }
      if(shared != nullptr) shared->ready = true;
      else { cachedCoefficient = coefficient; cachedTriangle = triangle; cachedNodes = prepared == nullptr ? std::vector<double>() : prepared->data->GetNodalValues(); }
      ++Statistics().geometryBuilds;
    }
    else ++Statistics().geometryHits;
    std::array<EndpointStripDirection,2> localDirections;
    if(shared == nullptr) localDirections = geometry;
    std::array<EndpointStripDirection,2>& directions = shared == nullptr ? localDirections : geometry;
    for(EndpointStripDirection& direction : directions) direction.prepared = prepared;
    if(prepared == nullptr && gradient != nullptr) { directions[0].gradient = *gradient; SurfaceGradientTranspose(*gradient,directions[1].gradient); }
    for(unsigned d = 0; d < 2; ++d) { directions[d].metricScale = metricScale; if(inverseJacobian != nullptr) directions[d].inverseJacobian = *inverseJacobian; }
    if(coordinates != nullptr) { directions[0].coordinates = *coordinates; SurfaceGradientTranspose(*coordinates,directions[1].coordinates); }
    for(unsigned d = 0; d < 2; ++d) { directions[d].fullBoundaryDelta = fullBoundaryDelta; directions[d].inverseSurface = inverseSurface; directions[d].normalComponent = normalComponent; if(parent != nullptr) directions[d].parent = LineIntegration::MomentCoordinates(parent,d+1U); directions[d].requested = LineIntegration::MomentRequest(degree,requested,d+1U,computeDelta); }
    const unsigned first = requestedDirection != 0 ? requestedDirection-1U : PreferredDirection() == 0 ? (directions[1].score < directions[0].score ? 1U : 0U) : PreferredDirection()-1U;
    std::string resolutionFailure;
    std::string accuracyFailure;
    for(unsigned attempt = 0; attempt < (requestedDirection == 0 ? 2U : 1U); ++attempt) {
      const unsigned axis = attempt == 0 ? first : 1U-first;
      if(!std::isfinite(directions[axis].score)) continue;
      std::vector<long double> result;
      std::vector<long double> resultError;
      unsigned localEvaluations = 0;
      unsigned localAccepted = 0;
      try {
        IntegrateDirection(directions[axis],degree,computeDelta,absoluteH,absoluteD,relative,maximumDepth,maximumEvaluations-evaluations,result,resultError,localEvaluations,localAccepted,rules,parentChecksError);
        if(axis == 1) {
          const unsigned count = result.size()/2U;
          for(unsigned i = 0; i <= degree; ++i) for(unsigned j = i+1U; j <= degree-i; ++j) for(unsigned p = 0; p < 2; ++p) { std::swap(result[p*count+LineSliceUtilities::MomentIndex(degree,i,j)],result[p*count+LineSliceUtilities::MomentIndex(degree,j,i)]); std::swap(resultError[p*count+LineSliceUtilities::MomentIndex(degree,i,j)],resultError[p*count+LineSliceUtilities::MomentIndex(degree,j,i)]); }
        }
        values.swap(result);
        errors.swap(resultError);
        evaluations += localEvaluations;
        accepted += localAccepted;
        selected = axis+1U;
        ++Statistics().completed;
        ++Statistics().directions[axis];
        return true;
      }
      catch(const QuadratureAccuracyRetry& error) { evaluations += localEvaluations; Statistics().failure = error.what(); accuracyFailure = error.what(); if(evaluations >= maximumEvaluations) break; }
      catch(const OuterQuadratureResolutionError& error) { evaluations += localEvaluations; Statistics().failure = error.what(); resolutionFailure = error.what(); if(evaluations >= maximumEvaluations) break; }
      catch(const std::runtime_error& error) { evaluations += localEvaluations; Statistics().failure = error.what(); if(evaluations >= maximumEvaluations) break; }
    }
    ++Statistics().rejected;
    if(!accuracyFailure.empty()) throw QuadratureAccuracyRetry(accuracyFailure);
    if(!resolutionFailure.empty() && evaluations < maximumEvaluations) throw OuterQuadratureResolutionError(resolutionFailure);
    return false;
  }

private:
  static long double Derivative(const std::vector<std::vector<long double>>& coefficient, long double x, long double y, unsigned dx, unsigned dy) {
    long double value = 0;
    for(unsigned i = dx; i < 3; ++i) for(unsigned j = dy; j < 3; ++j) {
      long double term = coefficient[i][j]*ReferencePower(x,i-dx)*ReferencePower(y,j-dy);
      for(unsigned k = 0; k < dx; ++k) term *= i-k;
      for(unsigned k = 0; k < dy; ++k) term *= j-k;
      value += term;
    }
    return value;
  }

  static std::vector<std::vector<long double>> Field(const std::vector<std::vector<long double>>& coefficient) {
    std::vector<std::vector<long double>> field(3,std::vector<long double>(3));
    for(unsigned i = 0; i < 3; ++i) for(unsigned j = 0; j < 3; ++j) field[2U-j][i] = coefficient[i][j];
    for(unsigned n = 0; n < 3; ++n) LineSliceUtilities::Trim(field[n]);
    return field;
  }

  static void Classify(const EndpointStripDirection& data, long double x, EndpointStripInterval& interval) {
    if(data.prepared == nullptr) throw std::logic_error("Curve classification requires prepared data.");
    const CutFemLevelSetData::LineAnalysis& analysis = data.prepared->Analyze(data.order,x);
    if(analysis.identicallyZero) throw std::runtime_error("A projection contains an entire zero fiber.");
    interval.signs.clear();
    interval.boundary.clear();
    std::vector<long double> cuts(1,0);
    for(unsigned n = 0; n < analysis.rootCount; ++n) { interval.signs.push_back(analysis.roots[n].derivative > 0 ? 1 : -1); interval.boundary.push_back(analysis.roots[n].boundary); if(analysis.roots[n].boundary == 0) cuts.push_back(analysis.roots[n].coordinate); }
    cuts.push_back(data.triangle ? 1-x : 1);
    interval.positive.assign(cuts.size()-1,0);
    for(unsigned n = 1; n < cuts.size(); ++n) { const long double middle = cuts[n-1]+(cuts[n]-cuts[n-1])/2; for(unsigned part = 0; part < analysis.positiveIntervalCount; ++part) if(middle >= analysis.positiveIntervals[part][0] && middle <= analysis.positiveIntervals[part][1]) interval.positive[n-1] = 1; }
    interval.phase = analysis.positiveIntervalCount == 0 ? 0 : 1;
  }

  static bool Tangent(const EndpointStripDirection& data, long double x) {
    const long double a = PolynomialValue(data.field[0],x);
    const long double b = PolynomialValue(data.field[1],x);
    if(a == 0) return false;
    const long double y = -b/(2*a);
    const long double padding = 4096*std::numeric_limits<long double>::epsilon();
    if(y < (0.0L)-padding || y > (data.triangle ? 1-x : 1)+padding) return false;
    const long double derivative = Derivative(data.coefficient,x,y,1,0);
    const long double norm = LineSliceUtilities::PolynomialNorm(data.field[0])+LineSliceUtilities::PolynomialNorm(data.field[1])+LineSliceUtilities::PolynomialNorm(data.field[2]);
    if(std::abs(derivative) <= padding*norm) throw std::runtime_error("A tangency strip requires a regular simple fold.");
    return true;
  }

  static void BuildDirection(const std::vector<std::vector<long double>>& coefficient, bool triangle, unsigned order, const std::vector<std::vector<std::vector<long double>>>* gradient, EndpointStripDirection& data, const PreparedPlane* prepared = nullptr) {
    data.prepared = prepared;
    data.coefficient = coefficient;
    data.triangle = triangle ? 1U : 0U;
    data.order = order;
    if(order == 2) for(unsigned i = 0; i < 3; ++i) for(unsigned j = i+1U; j < 3; ++j) std::swap(data.coefficient[i][j],data.coefficient[j][i]);
    if(prepared != nullptr ? prepared->data->GetZeroFiberStatus(PreparedPlane::InnerAxis(order)) == 1 : LineIntegration::HasVerticalFiber(data.coefficient,1)) throw std::runtime_error("A projection contains an entire zero fiber.");
    data.field = Field(data.coefficient);
    const long double fieldNorm = std::max(LineSliceUtilities::PolynomialNorm(data.field[0]),std::max(LineSliceUtilities::PolynomialNorm(data.field[1]),LineSliceUtilities::PolynomialNorm(data.field[2])));
    if(LineSliceUtilities::PolynomialNorm(data.field[0])+LineSliceUtilities::PolynomialNorm(data.field[1]) <= 64*std::sqrt(std::numeric_limits<long double>::epsilon())*fieldNorm) throw std::runtime_error("A nearly parallel projection retains the transverse direction.");
    if(gradient != nullptr) { if(order == 1) data.gradient = *gradient; else SurfaceGradientTranspose(*gradient,data.gradient); }
    const LineIntegrationStrip strip = {0.0L,1,0.0L,0,1,triangle ? -1.0L : 0.0L};
    data.lowerZero = prepared == nullptr ? LineIntegration::BoundaryIsZero(data.coefficient,strip.lowerConstant,0) : prepared->ZeroBoundary(order,false);
    data.upperZero = prepared == nullptr ? LineIntegration::BoundaryIsZero(data.coefficient,1,strip.upperSlope) : prepared->ZeroBoundary(order,true);
    std::vector<long double> events;
    std::vector<long double> candidates;
    LineIntegration::CollectEvents(data.coefficient,strip,events,&candidates,false,prepared,order);
    LineSliceUtilities::PolynomialRoots(data.field[0],strip.left,strip.right,events);
    LineSliceUtilities::SortDistinct(events);
    std::vector<long double> tangencies;
    for(unsigned n = 0; n < candidates.size(); ++n) if(Tangent(data,candidates[n])) tangencies.push_back(candidates[n]);
    data.score = 0;
    for(unsigned n = 1; n < events.size(); ++n) {
      if(!(events[n] > events[n-1U])) continue;
      EndpointStripInterval interval;
      interval.left = events[n-1U];
      interval.right = events[n];
      interval.leftTangent = std::find(tangencies.begin(),tangencies.end(),interval.left) != tangencies.end();
      interval.rightTangent = std::find(tangencies.begin(),tangencies.end(),interval.right) != tangencies.end();
      const long double middle = interval.left+0.5L*(interval.right-interval.left);
      Classify(data,middle,interval);
      if(!interval.signs.empty()) {
        data.score += 1+2*(interval.leftTangent+interval.rightTangent);
        const std::vector<long double> roots = QuadraticRoots(PolynomialValue(data.field[0],middle),PolynomialValue(data.field[1],middle),PolynomialValue(data.field[2],middle));
        for(unsigned r = 0; r < roots.size(); ++r) if(roots[r] > strip.lowerConstant && roots[r] < (triangle ? 1-middle : 1)) {
          const long double dx = Derivative(data.coefficient,middle,roots[r],1,0);
          const long double dy = Derivative(data.coefficient,middle,roots[r],0,1);
          data.score += 0.05L*std::min(10.0L,std::abs(dx)/std::max(std::abs(dy),std::numeric_limits<long double>::min()));
        }
      }
      data.intervals.push_back(interval);
    }
  }

  static CurveFiberRoots FindFiber(const EndpointStripDirection& data, const EndpointStripInterval& interval, const OuterIntervalPoint& point) {
    CurveFiberRoots fiber = {};
    const long double parameter = point.parameter;
    const long double offset = point.offset;
    const long double x = point.coordinate;
    const long double jacobian = point.jacobian;
    long double a = 0, b = 0, c = 0, derivative = 0, regularDerivative = 0;
    const CutFemLevelSetData::LineAnalysis* analysis = nullptr;
    if(interval.mapping == 0 && data.prepared != nullptr) {
      analysis = &data.prepared->Analyze(data.order,x);
      if(analysis->identicallyZero || analysis->rootCount != interval.signs.size()) throw std::runtime_error("Prepared root topology changed within an interval.");
      if(analysis->rootCount != 0) derivative = std::abs(data.prepared->WorkingDerivative(data.order,analysis->roots[0]));
    }
    else {
      a = PolynomialValue(data.field[0],x);
      b = PolynomialValue(data.field[1],x);
      c = PolynomialValue(data.field[2],x);
      if(interval.mapping == 0) derivative = a == 0 ? std::abs(b) : std::sqrt(std::max(0.0L,std::fma(-4*a,c,b*b)));
      else {
        const long double reduced = interval.discriminantConstant/(parameter*parameter)+interval.mapping*interval.delta*PolynomialValue(interval.reducedDiscriminant,offset);
        if(!(reduced > 0)) throw std::runtime_error("An endpoint map requires a positive simple-fold discriminant.");
        regularDerivative = std::sqrt(reduced);
        derivative = parameter*regularDerivative;
      }
    }
    if(interval.signs.empty()) return fiber;
    if(!(derivative > 0)) throw std::runtime_error("A bulk node reached a singular fiber.");
    fiber.derivative = derivative;
    fiber.surfaceRatio = interval.mapping == 0 ? 1.0L/derivative : 2*interval.delta/regularDerivative;
    if(interval.mapping != 0 && point.precisionProbe) fiber.surfaceRatio *= jacobian/(2*interval.delta*parameter);
    const long double lower = 0.0L;
    const long double upper = data.triangle ? 1-x : 1;
    if(interval.signs.size() > fiber.roots.size()) throw std::logic_error("A quadratic fiber can have at most two roots.");
    for(unsigned r = 0; r < interval.signs.size(); ++r) {
      long double root = interval.boundary[r] < 0 ? lower : upper;
      if(analysis != nullptr) root = data.prepared->RootCoordinate(data.order,analysis->roots[r]);
      else if(interval.boundary[r] == 0) {
        const long double denominator = b+interval.signs[r]*derivative;
        root = a == 0 ? -c/b : (interval.signs[r]*b >= 0 && denominator != 0 ? -2*c/denominator : (-b+interval.signs[r]*derivative)/(2*a));
      }
      if(!std::isfinite(root) || root < lower-1e-12L || root > upper+1e-12L) throw std::runtime_error("Cached root topology is inconsistent with a quadrature node.");
      fiber.roots[r] = root;
    }
    return fiber;
  }

  static const PhysicalCurveFiber& SharedFiber(CurveStripSamples& samples, const EndpointStripDirection& data, const EndpointStripInterval& interval, const OuterIntervalPoint& point) {
    const std::map<long double,PhysicalCurveFiber>::iterator entry = samples.fibers.lower_bound(point.parameter);
    if(entry != samples.fibers.end() && entry->first == point.parameter) return entry->second;
    PhysicalCurveFiber fiber;
    fiber.geometry = FindFiber(data,interval,point);
    for(unsigned r = 0; r < interval.signs.size(); ++r) {
      const long double x = point.coordinate, y = fiber.geometry.roots[r];
      fiber.metric[r] = data.prepared->EvaluateMetric(data.order,x,y);
    }
    return samples.fibers.emplace_hint(entry,point.parameter,std::move(fiber))->second;
  }

  static void Sample(const EndpointStripDirection& data, const EndpointStripInterval& interval, unsigned degree, const OuterIntervalPoint& point, const std::vector<unsigned char>& active, std::vector<long double>& values, CurveStripSamples* samples = nullptr) {
    const unsigned count = (degree+1U)*(degree+2U)/2U;
    const bool batch = active.size() == 5U*count;
    const long double x = point.coordinate, jacobian = point.jacobian;
    const long double parentX = LineSliceUtilities::ParentCoordinate(data.parent[1],x,data.parent[0]);
    const PhysicalCurveFiber* shared = samples == nullptr || point.precisionProbe || batch ? nullptr : &SharedFiber(*samples,data,interval,point);
    CurveFiberRoots local;
    if(shared == nullptr) local = FindFiber(data,interval,point);
    const CurveFiberRoots& fiber = shared == nullptr ? local : shared->geometry;
    const bool positive = std::find(active.begin(),active.begin()+count,1) != active.begin()+count;
    const bool surface = !batch && std::find(active.begin()+count,active.end(),1) != active.end();
    values.assign(active.size()+(static_cast<unsigned>(positive)+static_cast<unsigned>(surface))*(degree+1U),0);
    long double* h = values.data()+active.size();
    long double* d = h+(positive ? degree+1U : 0U);
    if(positive) {
      std::array<long double,4> cuts = {};
      unsigned cutsCount = 1;
      for(unsigned r = 0; r < interval.signs.size(); ++r) if(interval.boundary[r] == 0) cuts[cutsCount++] = fiber.roots[r];
      cuts[cutsCount] = data.triangle ? 1-x : 1;
      for(unsigned r = 0; r < interval.positive.size(); ++r) if(interval.positive[r] != 0) {
        const long double parentLeft = LineSliceUtilities::ParentCoordinate(data.parent[3],cuts[r],data.parent[2]);
        const long double parentRight = LineSliceUtilities::ParentCoordinate(data.parent[3],cuts[r+1U],data.parent[2]);
        long double power = 1;
        long double geometric = 0;
        for(unsigned j = 0; j <= degree; ++j) { geometric = power+parentLeft*geometric; h[j] += (cuts[r+1U]-cuts[r])*geometric/(j+1U); power *= parentRight; }
      }
    }
    if(batch) {
      for(unsigned r = 0; r < interval.signs.size(); ++r) {
        const long double root = fiber.roots[r];
        const long double factor = (interval.boundary[r] == 0 || data.fullBoundaryDelta ? 1.0L : 0.5L)*fiber.surfaceRatio*data.parent[4];
        LineIntegration::AddPhysicalSurfaceMoments(degree,parentX,LineSliceUtilities::ParentCoordinate(data.parent[3],root,data.parent[2]),factor,data.prepared->EvaluateMetric(data.order,x,root),active,values);
      }
      if(data.prepared->statistics != nullptr && interval.mapping != 0) data.prepared->statistics->endpointSamples += interval.signs.size();
    }
    else if(surface) {
      for(unsigned r = 0; r < interval.signs.size(); ++r) {
        const long double root = fiber.roots[r];
        long double weight = (interval.boundary[r] == 0 || data.fullBoundaryDelta ? 1.0L : 0.5L)*fiber.surfaceRatio;
        if(shared != nullptr) weight *= shared->metric[r].Factor(data.inverseSurface,data.normalComponent);
        else if(data.prepared != nullptr && data.prepared->metric != nullptr) weight *= data.prepared->EvaluateMetric(data.order,x,root).Factor(data.inverseSurface,data.normalComponent);
        else if(data.prepared != nullptr) weight *= fiber.derivative*data.prepared->Density(data.order,x,root,interval.signs[r]*fiber.derivative);
        else if(!data.gradient.empty()) weight *= SurfaceGradientFactor(data.gradient,x,root,data.inverseSurface,data.normalComponent);
        if(data.prepared != nullptr && data.prepared->statistics != nullptr && interval.mapping != 0) ++data.prepared->statistics->endpointSamples;
        const long double parentRoot = LineSliceUtilities::ParentCoordinate(data.parent[3],root,data.parent[2]);
        long double power = 1;
        for(unsigned j = 0; j <= degree; ++j) { d[j] += weight*power; power *= parentRoot; }
      }
    }
    if(interval.mapping == 0) ++Statistics().bulkSamples; else ++Statistics().stripSamples;
    if(batch && !positive) return;
    long double power = 1;
    for(unsigned i = 0; i <= degree; ++i) {
      for(unsigned j = 0; j <= degree-i; ++j) {
        const unsigned n = LineSliceUtilities::MomentIndex(degree,i,j);
        if(active[n]) values[n] = data.parent[4]*jacobian*power*h[j]; else ++Statistics().inactiveComponents;
        if(!batch) { if(active[count+n]) values[count+n] = data.parent[4]*power*d[j]; else ++Statistics().inactiveComponents; }
      }
      power *= parentX;
    }
    values.resize(active.size());
  }

  static void CurveSample(EndpointCurveContext& context, const OuterIntervalPoint& point, const std::vector<unsigned char>& active, std::vector<long double>& values, std::vector<long double>& errors, long double absoluteH, long double absoluteD, long double relative) {
    HexAdaptiveBudget::Charge();
    ++*context.evaluations;
    Sample(*context.data,context.interval,context.degree,point,active,values,context.samples);
    errors.clear();
  }

  static void IntegrateDirection(const EndpointStripDirection& data, unsigned degree, bool computeDelta, long double absoluteH, long double absoluteD, long double relative, unsigned maximumDepth, unsigned maximumEvaluations, std::vector<long double>& values, std::vector<long double>& errors, unsigned& evaluations, unsigned& accepted, const OuterQuadratureRules& rules = OuterQuadratureRules(), bool parentChecksError = false) {
    const unsigned count = (degree+1U)*(degree+2U)/2U;
    values.assign(2U*count,0);
    errors.assign(values.size(),0);
    const long double intervalBudget = 1.0L/std::max(1U,static_cast<unsigned>(data.intervals.size()));
    const LineIntegrationStrip strip = {0.0L,1,0.0L,0,1,data.triangle ? -1.0L : 0.0L};
    for(unsigned k = 0; k < data.intervals.size(); ++k) {
      const EndpointStripInterval& interval = data.intervals[k];
      if(interval.signs.empty()) { if(interval.phase > 0) LineIntegration::FullStripMoments(degree,strip,interval.left,interval.right,values,errors,&data.parent,&data.requested); ++accepted; continue; }
      std::vector<unsigned char> active = data.requested;
      if(!computeDelta) std::fill(active.begin()+count,active.end(),0);
      const unsigned leftExponent = interval.leftTangent || LineIntegration::NearEndpoint(data.coefficient,interval.left,1,interval.right-interval.left,data.prepared,data.order) ? 2U : 1U;
      const unsigned rightExponent = interval.rightTangent || LineIntegration::NearEndpoint(data.coefficient,interval.right,-1,interval.right-interval.left,data.prepared,data.order) ? 2U : 1U;
      const std::vector<OuterInterval> plan = OuterIntervalQuadrature::Plan(interval.left,interval.right,leftExponent,rightExponent,2,interval.leftTangent,interval.rightTangent);
      for(unsigned part = 0; part < plan.size(); ++part) {
        EndpointCurveContext context;
        if(data.prepared != nullptr && data.prepared->endpoints != nullptr) {
          std::vector<std::array<CurveStripSamples,2>>& strips = data.prepared->endpoints->strips[data.order-1U];
          if(strips.empty()) strips.resize(data.intervals.size());
          context.samples = &strips[k][part];
        }
        context.data = &data;
        context.interval = interval;
        context.degree = degree;
        context.evaluations = &evaluations;
        context.interval.mapping = plan[part].mapping;
        context.interval.endpoint = plan[part].endpoint;
        context.interval.delta = plan[part].delta;
        const LineIntegrationDiscriminant discriminant = LineIntegration::EndpointDiscriminant(data.coefficient,plan[part],data.prepared,data.order);
        context.interval.discriminantConstant = discriminant.constant;
        context.interval.reducedDiscriminant = discriminant.coefficient;
        const unsigned blocks = data.prepared == nullptr ? 0 : data.prepared->surfaceBlocks;
        OuterIntervalQuadrature::Adaptive(context,CurveSample,plan[part],plan[part].mapping == 0 ? plan[part].left : 0,plan[part].mapping == 0 ? plan[part].right : 1,intervalBudget*absoluteH/plan.size(),intervalBudget*absoluteD/plan.size(),relative,0,maximumDepth,maximumEvaluations,evaluations,accepted,2,active,values,errors,rules,blocks ? &context.samples->panel : nullptr,degree,data.normalComponent+2,blocks);
      }
    }
    if(!parentChecksError) CheckQuadratureTolerance("Endpoint curve moments","accumulated non-graph error exceeds tolerance",values,errors,absoluteH,absoluteD,relative,&data.requested);
  }
};

}



#endif
