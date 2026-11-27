#ifndef FEMUS_PREPARED_SURFACE_ENDPOINT_INTEGRATION_HPP
#define FEMUS_PREPARED_SURFACE_ENDPOINT_INTEGRATION_HPP


#include "PlanarEndpointIntegration.hpp"
#include "Hex27LevelSetMoments.hpp"
#include <array>
#include <utility>
#include "EndpointProjection.hpp"

namespace FELevelSetMoments {

struct SurfaceEndpointStatistics {
  unsigned long long endpointStrips = 0;
  unsigned long long graphCells = 0;
  unsigned long long weakGraphs = 0;
  unsigned long long generalSurfaces = 0;
  unsigned long long quadCalls = 0;
  unsigned long long triCalls = 0;
  unsigned long long outerSamples = 0;
  unsigned long long eventBuilds = 0;
  unsigned long long criticalSearches = 0;
  unsigned long long integrationPasses = 0;
  unsigned long long acceptedComponents = 0;
  unsigned long long skippedComponents = 0;


  unsigned directions[3] = {0,0,0};
};

struct SurfaceSlice {
  CutFemLevelSetData field;
  PreparedPlane plane;
  std::vector<long double> outerPowers;
  std::vector<std::vector<long double>> metric;
  std::vector<std::vector<long double>> coefficient;
  std::vector<unsigned> boundary;
  std::array<long double,5> parent = {0,1,0,1,1};
};

struct SharedSurfaceSlice {
  SurfaceSlice slice;
  SharedGraphStrips graphs;
  EndpointStripGeometry endpoints;
  bool ready = false;
};

struct SharedSurfaceSlices {
  std::array<std::map<long double,SharedSurfaceSlice>,3> axes;
  unsigned outer = 3;
  unsigned surfaceBlocks = 0;
};

struct SurfaceEndpointDomain {
  SharedSurfaceSlices* shared = nullptr;
  bool tetrahedron = false;
  bool wedge = false;
  std::vector<std::array<long double,3>> vertices;

};

struct SurfaceEndpointData {
  const CutFemLevelSetData* prepared = nullptr;
  const std::vector<std::vector<long double>>* physicalMetric = nullptr;
  unsigned metricDegree = 0;
  unsigned long long metricRevision = 0;
  bool referenceSurface = false;
  long double normalization = 1;
  SurfaceSlice slice;
  PreparedStatistics* statistics = nullptr;
  EndpointProjection* projection = nullptr;
  std::vector<std::array<unsigned,3>> powers;
  unsigned degree = 0;
  unsigned maximumDepth = 24;
  unsigned maximumEvaluations = 200000;
  unsigned evaluations = 0;
  unsigned activeOuter = 3;
  unsigned evaluationLimit = 0;
  unsigned accepted = 0;
  unsigned graphAxis = 0;
  unsigned preferredInner = 3;
  unsigned preferredOuter = 3;
  bool wedge = false;
  std::vector<unsigned> zeroFaces;
  long double domainVolume = 1.0L;
  std::vector<unsigned char> requested;
  std::array<unsigned,3> innerCounts = {0,0,0};
  std::array<unsigned,3> outerCounts = {0,0,0};
  bool computeDelta = true;
  bool computePositive = true;
  bool inverseSurface = false;
  int normalComponent = -1;
  bool retainUncertified = false;
  long double absoluteH = 0.0L;
  long double absoluteD = 0.0L;
  long double relative = 0.0L;
  OuterQuadratureRules quadratureRules;

  unsigned RemainingEvaluations() const { return evaluationLimit-std::min(evaluationLimit,evaluations); }
};

struct SurfaceOuterContext {
  SurfaceEndpointData* data = nullptr;
  const SurfaceEndpointDomain* cell = nullptr;
  unsigned outer = 0;

};

class SurfaceEndpointIntegration {
public:
  // Integrates one parent element through full QUAD/TRI slices and endpoint quadrature.
  static SurfaceEndpointStatistics& Statistics() {
    static thread_local SurfaceEndpointStatistics data;
    return data;
  }

  static long double Determinant(const std::array<long double,3>& first, const std::array<long double,3>& second, const std::array<long double,3>& third) {
    return std::fma(first[0],std::fma(second[1],third[2],-second[2]*third[1]),std::fma(-first[1],std::fma(second[0],third[2],-second[2]*third[0]),first[2]*std::fma(second[0],third[1],-second[1]*third[0])));
  }



  static long double Volume(const SurfaceEndpointDomain& cell) {
    if(cell.wedge) return 0.5L;
    if(!cell.tetrahedron) return (cell.vertices[1][0]-cell.vertices[0][0])*(cell.vertices[1][1]-cell.vertices[0][1])*(cell.vertices[1][2]-cell.vertices[0][2]);

    std::array<long double,3> edges[3];
    for(unsigned i = 0; i < 3; ++i) for(unsigned d = 0; d < 3; ++d) edges[i][d] = cell.vertices[i+1U][d]-cell.vertices[0][d];
    return std::abs(Determinant(edges[0],edges[1],edges[2]))/6.0L;
  }

  static void Bounds(const SurfaceEndpointDomain& cell, std::array<long double,3>& lower, std::array<long double,3>& upper) {
    lower = upper = cell.vertices[0];
    for(unsigned i = 1; i < cell.vertices.size(); ++i) for(unsigned d = 0; d < 3; ++d) {
      lower[d] = std::min(lower[d],cell.vertices[i][d]);
      upper[d] = std::max(upper[d],cell.vertices[i][d]);
    }
  }

  static int Phase(const SurfaceEndpointData& data, const SurfaceEndpointDomain& cell) {
    if(data.computeDelta) for(unsigned n = 0; n < data.zeroFaces.size(); ++n) if(data.zeroFaces[n] != 0) return 0;
    return data.prepared->GetPhase();
  }

  static long double IntegralPower(long double left, long double right, unsigned degree) {
    long double result = 0.0L;
    long double power = 1.0L;
    for(unsigned i = 0; i <= degree; ++i) {
      result = power+left*result;
      power *= right;
    }
    return (right-left)*result/(degree+1U);
  }

  static long double TetMoment(const SurfaceEndpointDomain& cell, unsigned first, unsigned second, unsigned third) {

    bool standard = true;
    for(unsigned vertex = 0; vertex < 4; ++vertex) for(unsigned axis = 0; axis < 3; ++axis) standard = standard && cell.vertices[vertex][axis] == (vertex == axis+1U ? 1.0L : 0.0L);
    if(standard) {
      long double value = 1.0L;
      for(unsigned n = 2; n <= first; ++n) value *= n;
      for(unsigned n = 2; n <= second; ++n) value *= n;
      for(unsigned n = 2; n <= third; ++n) value *= n;
      for(unsigned n = 2; n <= first+second+third+3U; ++n) value /= n;
      return value;
    }
    std::vector<long double> coefficients(1,1.0L);
    const unsigned powers[3] = {first,second,third};
    unsigned degree = 0;
    for(unsigned axis = 0; axis < 3; ++axis) for(unsigned repetition = 0; repetition < powers[axis]; ++repetition) {
      ++degree;
      std::vector<long double> next((degree+1U)*(degree+2U)*(degree+3U)/6U,0.0L);
      for(unsigned i = 0; i <= degree; ++i) for(unsigned j = 0; j <= degree-i; ++j) for(unsigned k = 0; k <= degree-i-j; ++k) {
        const unsigned zero = degree-i-j-k;
        long double value = 0.0L;
        if(zero != 0) value += zero*cell.vertices[0][axis]*coefficients[HexMomentIndex(i,j,k)];
        if(i != 0) value += i*cell.vertices[1][axis]*coefficients[HexMomentIndex(i-1U,j,k)];
        if(j != 0) value += j*cell.vertices[2][axis]*coefficients[HexMomentIndex(i,j-1U,k)];
        if(k != 0) value += k*cell.vertices[3][axis]*coefficients[HexMomentIndex(i,j,k-1U)];
        next[HexMomentIndex(i,j,k)] = value/degree;
      }
      coefficients.swap(next);
    }
    long double sum = 0.0L;
    for(unsigned i = 0; i < coefficients.size(); ++i) sum += coefficients[i];
    return Volume(cell)*sum/coefficients.size();
  }

  static void Full(const SurfaceEndpointData& data, const SurfaceEndpointDomain& cell, std::vector<long double>& values, std::vector<long double>& errors, const std::vector<unsigned char>& active, long double multiplier = 1.0L) {
    const unsigned count = data.powers.size();
    for(unsigned n = 0; n < count; ++n) {
      if(!active[n]) continue;
      long double value = cell.wedge ? ReferenceTriangleMoment(data.powers[n][0],data.powers[n][1])*IntegralPower(0,1,data.powers[n][2]) : cell.tetrahedron ? TetMoment(cell,data.powers[n][0],data.powers[n][1],data.powers[n][2]) : IntegralPower(cell.vertices[0][0],cell.vertices[1][0],data.powers[n][0])*IntegralPower(cell.vertices[0][1],cell.vertices[1][1],data.powers[n][1])*IntegralPower(cell.vertices[0][2],cell.vertices[1][2],data.powers[n][2]);
      value *= multiplier;
      values[n] += value;
      errors[n] += (64.0L+16.0L*data.degree)*std::numeric_limits<long double>::epsilon()*std::abs(value);
    }
  }

  static unsigned Direction(const SurfaceEndpointData& data, unsigned outer, bool& weak, long double* energy) {
    unsigned selected = 3;
    long double best = -1.0L;
    weak = false;
    for(unsigned axis = 0; axis < 3; ++axis) {
      const CutFemLevelSetData::GraphCertificate& certificate = data.prepared->GetGraphCertificate(axis);
      const long double minimum = certificate.bounds[0], maximum = certificate.bounds[1];
      energy[axis] = std::max(std::abs(minimum),std::abs(maximum));
      const long double lower = minimum > 0 ? minimum : (maximum < 0 ? -maximum : 0);
      if(!certificate.strict || lower == 0 || axis == outer) continue;
      const long double score = axis == data.preferredInner ? std::numeric_limits<long double>::infinity() : (lower > 0 ? 2+lower/std::max(energy[axis],std::numeric_limits<long double>::min()) : energy[axis]/(1+energy[axis]));
      const long double rank = data.prepared->HasCompleteLowerGraph(axis) ? score+4 : score;
      if(rank > best) {
        best = rank;
        selected = axis;
        weak = lower == 0.0L;
      }
    }
    return selected;
  }

  // A signed normal component weights the logarithm by its projection on the physical unit normal at the saddle.
  static bool HasWeightedSaddle(const SurfaceEndpointData& data, unsigned outer, EndpointAxisProjection& projection) {
    if(!projection.hasSaddle || data.normalComponent < 0) return projection.hasSaddle;
    if(data.physicalMetric == nullptr) return static_cast<unsigned>(data.normalComponent) == outer;
    if(projection.normalMetric != data.physicalMetric || projection.metricRevision != data.metricRevision) {
      projection.dominant.fill(false);
      for(const EndpointCriticalPoint& critical : projection.critical) if(critical.saddle) {
        std::array<long double,3> normal;
        for(unsigned d = 0; d < 3; ++d) normal[d] = std::abs(CutFemLevelSetData::EvaluatePolynomial((*data.physicalMetric)[d],3,data.metricDegree,critical.point));
        const long double largest = *std::max_element(normal.begin(),normal.end());
        for(unsigned d = 0; d < 3; ++d) if(normal[d] >= largest) projection.dominant[d] = true;
      }
      projection.normalMetric = data.physicalMetric;
      projection.metricRevision = data.metricRevision;
    }
    return projection.dominant[data.normalComponent];
  }

  static bool Independent(const SurfaceEndpointData& data, unsigned axis) {
    if(data.prepared->DependsOn(axis)) return false;
    if(!data.referenceSurface) return true;
    for(unsigned n = 0; n < data.prepared->GetRootDimension(); ++n) {
      const std::vector<long double>& gradient = data.physicalMetric == nullptr ? data.prepared->GetRootDerivativeCoefficients(n) : (*data.physicalMetric)[n];
      const unsigned size = SurfacePolynomialCubeSize(gradient.size());
      for(unsigned i = 0; i < size; ++i) for(unsigned j = 0; j < size; ++j) for(unsigned k = 0; k < size; ++k) {
        const unsigned powers[3] = {i,j,k};
        if(powers[axis] != 0 && gradient[size*size*i+size*j+k] != 0.0L) return false;
      }
    }
    return true;
  }

  static void Sample(SurfaceEndpointData& data, const SurfaceEndpointDomain& cell, unsigned outer, long double coordinate, const std::vector<unsigned char>& active, std::vector<long double>& values, std::vector<long double>& errors, long double allocation) {
    HexAdaptiveBudget::Charge();
    ++data.evaluations;
    ++Statistics().outerSamples;
    unsigned first;
    unsigned second;
    Hex27OtherAxes(outer,first,second);
    unsigned degree = 0;
    const unsigned count = data.powers.size();
    for(unsigned n = 0; n < count; ++n) if(active[n] || active[count+n]) degree = std::max(degree,data.powers[n][first]+data.powers[n][second]);
    const unsigned sliceCount = (degree+1U)*(degree+2U)/2U;
    const unsigned preferred = data.graphAxis < 3 ? data.graphAxis : data.preferredInner;
    const unsigned requestedDirection = preferred < 3 && preferred != outer ? (preferred == first ? 2U : 1U) : 0;
    std::vector<unsigned char> required(2U*sliceCount,0);
    for(unsigned n = 0; n < count; ++n) for(unsigned pair = 0; pair < 2; ++pair) if(active[pair*count+n]) required[pair*sliceCount+ReferenceMomentIndex2D(degree,data.powers[n][first],data.powers[n][second])] = 1;
    SharedSurfaceSlice* shared = cell.shared == nullptr ? nullptr : &cell.shared->axes[outer][coordinate];
    SurfaceSlice& slice = shared == nullptr ? data.slice : shared->slice;
    if(shared == nullptr || !shared->ready) {
      data.prepared->Restrict(outer,coordinate,slice.field,data.referenceSurface && data.physicalMetric == nullptr);
      if(data.statistics != nullptr) ++data.statistics->surfaceRestrictions;
      if(!(slice.field.GetParentMeasureScale() > 0)) throw OuterQuadratureResolutionError("A prepared 3D slice reached coordinate resolution.");
      if(data.physicalMetric != nullptr) { data.prepared->RestrictComponents(outer,coordinate,data.metricDegree,*data.physicalMetric,slice.metric); if(data.statistics != nullptr) ++data.statistics->metricRestrictions; }
      slice.plane.Bind(slice.field,data.normalization,data.referenceSurface,data.inverseSurface,data.normalComponent,data.physicalMetric == nullptr ? nullptr : &slice.metric,data.metricDegree,data.statistics);
      slice.outerPowers.resize(data.degree+1);
      slice.outerPowers[0] = 1;
      for(unsigned k = 1; k <= data.degree; ++k) slice.outerPowers[k] = coordinate*slice.outerPowers[k-1];
      slice.coefficient = PlanarCoefficients(slice.field,data.normalization);
      slice.boundary = slice.plane.Boundaries();
      const std::vector<long double>& origin = slice.field.GetParentOrigin();
      const std::vector<std::vector<long double>>& map = slice.field.GetParentMap();
      slice.parent = {origin[first],map[first][0],origin[second],map[second][1],slice.field.GetParentMeasureScale()};
      if(shared != nullptr) { slice.plane.graphs = &shared->graphs; slice.plane.endpoints = &shared->endpoints; shared->ready = true; }
    }
    slice.plane.inverseSurface = data.inverseSurface;
    slice.plane.normalComponent = data.normalComponent;
    slice.plane.surfaceBlocks = shared != nullptr && outer == cell.shared->outer ? cell.shared->surfaceBlocks : 0;
    const bool triangleSlice = slice.field.GetGeometry() == TRI;
    std::vector<long double> moments;
    std::vector<long double> momentErrors;
    unsigned evaluations = 0;
    unsigned accepted = 0;
    unsigned selected = 0;
    try {
      if(triangleSlice) ++Statistics().triCalls; else ++Statistics().quadCalls;
      PlanarEndpointIntegration::Integrate(slice.coefficient,degree,triangleSlice,data.computeDelta,0.01L*allocation*data.absoluteH,0.01L*allocation*data.absoluteD,0.01L*data.relative,data.maximumDepth,std::max(3U,data.RemainingEvaluations()),moments,momentErrors,evaluations,accepted,selected,nullptr,&slice.parent,&required,requestedDirection,false,&slice.boundary,data.quadratureRules,data.inverseSurface,data.normalComponent,&slice.plane,data.normalComponent >= 0);
    }
    catch(...) { data.evaluations += evaluations; throw; }
    data.evaluations += evaluations;
    values.assign(2U*count,0);
    errors.assign(2U*count,0);
    for(unsigned n = 0; n < count; ++n) {
      if(!active[n] && !active[count+n]) { ++Statistics().skippedComponents; continue; }
      const unsigned source = ReferenceMomentIndex2D(degree,data.powers[n][first],data.powers[n][second]);
      const long double power = slice.outerPowers[data.powers[n][outer]];
      for(unsigned pair = 0; pair < 2; ++pair) if(active[pair*count+n]) {
        values[pair*count+n] = power*moments[pair*sliceCount+source];
        errors[pair*count+n] = std::abs(power)*momentErrors[pair*sliceCount+source]+8*std::numeric_limits<long double>::epsilon()*std::abs(values[pair*count+n]);
      }
    }
  }

  static void OuterSample(SurfaceOuterContext& context, const OuterIntervalPoint& point, const std::vector<unsigned char>& active, std::vector<long double>& values, std::vector<long double>& errors, long double absoluteH, long double absoluteD, long double relative) {
    Sample(*context.data,*context.cell,context.outer,point.coordinate,active,values,errors,absoluteH/context.data->absoluteH);
    for(unsigned n = 0; n < active.size(); ++n) if(active[n]) { values[n] *= point.jacobian; errors[n] *= point.jacobian; }
  }

  static void Adaptive(SurfaceEndpointData& data, const SurfaceEndpointDomain& cell, unsigned outer, const OuterInterval& interval, long double budget, const std::vector<unsigned char>& requested, std::vector<long double>& total, std::vector<long double>& totalErrors, OuterWorkForecast* forecast) {
    SurfaceOuterContext context;
    context.data = &data;
    context.cell = &cell;
    context.outer = outer;
    const long double left = interval.mapping == 0 ? interval.left : 0, right = interval.mapping == 0 ? interval.right : 1;
    OuterIntervalQuadrature::Adaptive(context,OuterSample,interval,left,right,budget*data.absoluteH,budget*data.absoluteD,data.relative,0,data.maximumDepth,data.evaluationLimit,data.evaluations,data.accepted,3,requested,total,totalErrors,data.quadratureRules,nullptr,0,0,0,forecast);
    if(interval.mapping != 0) ++Statistics().endpointStrips;
  }

  static unsigned PanelSlices(const SurfaceEndpointData& data, const OuterInterval& interval) {
    return interval.logarithmic ? 20U : data.quadratureRules.Select(3,interval.mapping != 0);
  }

  // Price the other projections from their actual endpoint panels and the work observed on the first axis.
  static bool SelectHexRetry(SurfaceEndpointData& data, HexAdaptiveBudget& budget, double retryBudgetFraction) {
    const unsigned samples = budget.firstSamples[0]+budget.firstSamples[1]+budget.firstSamples[2];
    if(budget.attempt != 0 || samples < 8 || budget.firstPlanSlices == 0 || budget.Axis() >= 3) return false;
    const double pooledMean = (budget.firstWork[0]+budget.firstWork[1]+budget.firstWork[2])/samples;
    const double pooledSquare = (budget.firstSquaredWork[0]+budget.firstSquaredWork[1]+budget.firstSquaredWork[2])/samples;
    std::array<double,3> rate;
    double firstBaseline = 0;
    for(unsigned type = 0; type < rate.size(); ++type) {
      const unsigned count = budget.firstSamples[type];
      const double mean = count >= 8 ? budget.firstWork[type]/count : pooledMean;
      const double square = count >= 8 ? budget.firstSquaredWork[type]/count : pooledSquare;
      rate[type] = mean+std::sqrt(std::max(0.0,square-mean*mean));
      firstBaseline += budget.firstPlan[type]*rate[type];
    }
    const double firstEstimate = std::max(static_cast<double>(budget.Used()),budget.work.projectedWork[0]);
    const double refinement = std::max(1.0,firstEstimate/firstBaseline);
    unsigned best = 3;
    double least = std::numeric_limits<double>::infinity();
    for(unsigned axis = 0; axis < 3; ++axis) {
      if(axis == budget.Axis()) continue;
      bool weak;
      long double energy[3];
      const unsigned inner = Direction(data,axis,weak,energy);
      double estimate = rate[0];
      if(!Independent(data,axis)) {
        const std::vector<EndpointProjectionEvent>* events;
        try { events = &data.projection->Events(*data.prepared,axis,inner < 3 ? inner : data.preferredInner,inner < 3,Statistics().criticalSearches,Statistics().eventBuilds); }
        catch(const std::runtime_error&) { continue; }
        estimate = 0;
        for(unsigned n = 1; n < events->size(); ++n) {
          const EndpointProjectionEvent& a = (*events)[n-1], &b = (*events)[n];
          if(!(b.point > a.point)) continue;
          for(const OuterInterval& interval : OuterIntervalQuadrature::Plan(a.point,b.point,a.exponent,b.exponent,3,true,true,a.logarithmic,b.logarithmic)) {
            const double panel = PanelSlices(data,interval)*rate[OuterWorkForecast::RuleType(interval,interval.logarithmic)];
            estimate += panel;
            // Reserve one bisection for a transformed panel without a certified transverse graph.
            if(inner == 3 && interval.mapping != 0) estimate += panel+data.quadratureRules.Select(3,true)*rate[1];
          }
        }
      }
      estimate *= refinement;
      if(estimate > 0 && estimate < least) { best = axis; least = estimate; }
    }
    if(best == 3) return false;
    budget.work.retryEstimate = least;
    if(least > retryBudgetFraction*budget.limit) return false;
    budget.attempt = 1;
    budget.Axis() = best;
    return true;
  }

  static void IntegrateParent(SurfaceEndpointData& data, const SurfaceEndpointDomain& cell, std::vector<long double>& total, std::vector<long double>& totalErrors, unsigned costlyOuter = 3) {
    const std::vector<unsigned char> active = data.requested;
    const int phase = Phase(data,cell);
    if(phase != 0) { if(phase > 0) Full(data,cell,total,totalErrors,active); ++data.accepted; return; }
    HexAdaptiveBudget* bounded = HexAdaptiveBudget::Active();
    unsigned preferred = data.preferredOuter;
    const bool chooseShared = preferred == 3 && cell.shared != nullptr && cell.shared->surfaceBlocks != 0;
    if(chooseShared) {
      if(cell.shared->outer == 3 && !cell.wedge && !cell.tetrahedron && !data.prepared->HasCompleteLowerGraph(0) && !data.prepared->HasCompleteLowerGraph(1) && !data.prepared->HasCompleteLowerGraph(2)) cell.shared->outer = data.projection->SharedHexOuter(*data.prepared,data.quadratureRules.Select(2,false));
      preferred = cell.shared->outer;
    }
    if(data.preferredOuter < 3) {
      long double axial = 0;
      long double transverse = 0;
      for(unsigned axis = 0; axis < 3; ++axis) {
        const std::vector<long double>& derivative = data.prepared->GetDerivativeCoefficients(axis);
        long double norm = 0;
        for(unsigned n = 0; n < derivative.size(); ++n) norm += std::abs(derivative[n]);
        if(axis == data.preferredOuter) axial = norm; else transverse += norm;
      }
      if(axial > 0 && transverse <= 1e-10L*axial) preferred = data.preferredOuter = 3;
    }
    if(bounded != nullptr && bounded->Axis() < 3 && data.preferredOuter == 3) preferred = bounded->Axis();
    bool weak = false;
    long double energy[3];
    const unsigned inner = Direction(data,preferred,weak,energy);
    data.graphAxis = inner;
    if(inner < 3) ++Statistics().graphCells; else ++Statistics().generalSurfaces;
    std::vector<unsigned> axes;
    for(unsigned axis = 0; axis < 3; ++axis) if(axis != inner) axes.push_back(axis);
    for(unsigned i = 0; i < axes.size(); ++i) for(unsigned j = i+1U; j < axes.size(); ++j) if((axes[j] == preferred) || (axes[i] != preferred && energy[axes[j]] < energy[axes[i]])) std::swap(axes[i],axes[j]);
    const bool saddleSearch = inner == 3;
    const unsigned directionCount = axes.size();
    unsigned unchecked = directionCount;
    if(saddleSearch && data.preferredOuter == 3 && costlyOuter < 3) {
      const std::vector<unsigned>::iterator previous = std::find(axes.begin(),axes.end(),costlyOuter);
      std::rotate(previous,previous+1,axes.end());
    }
    std::runtime_error failure("No supported 3D endpoint projection.");
    std::vector<long double> best(total.size(),std::numeric_limits<long double>::quiet_NaN());
    std::vector<long double> bestErrors(total.size(),std::numeric_limits<long double>::infinity());
    bool available = false;
    bool accuracyFailure = false;
    unsigned accuracyOuter = 3;
    for(unsigned attempt = 0; attempt < axes.size(); ++attempt) {
      while(saddleSearch && data.preferredOuter == 3 && attempt < unchecked) {
        const unsigned candidate = axes[attempt];
        if(candidate == preferred || costlyOuter < 3 || !data.prepared->DependsOn(candidate)) break;
        EndpointAxisProjection& projection = data.projection->CriticalPoints(*data.prepared,candidate,Statistics().criticalSearches);
        if(!(chooseShared && preferred == 3 ? projection.hasSaddle : HasWeightedSaddle(data,candidate,projection))) break;
        std::rotate(axes.begin()+attempt,axes.begin()+attempt+1,axes.begin()+directionCount);
        --unchecked;
      }
      const unsigned outer = axes[attempt];
      if(data.preferredOuter < 3 && outer != data.preferredOuter) continue;
      if(bounded != nullptr && bounded->Axis() == 3) bounded->Axis() = outer;
      if(bounded != nullptr && data.preferredOuter == 3 && bounded->Axis() != outer) continue;
      if(data.activeOuter != outer) {
        data.activeOuter = outer;
        data.evaluationLimit = data.evaluations+std::min(data.maximumEvaluations,std::numeric_limits<unsigned>::max()-data.evaluations);
      }
      if(chooseShared) cell.shared->outer = outer;
      const bool hasAlternative = bounded == nullptr && data.preferredOuter == 3 && attempt+1U < axes.size();
      const bool forecastEnabled = bounded != nullptr || (!data.retainUncertified && data.preferredOuter == 3 && attempt+1U < directionCount);
      std::vector<long double> values(total.size(),0);
      std::vector<long double> errors(total.size(),0);
      const unsigned long long previousWarnings = QuadratureWarningCount();
      try {
        QuadratureAccuracyRetryScope accuracyScope(!data.retainUncertified);
        ++data.outerCounts[outer];
        if(inner < 3) ++data.innerCounts[inner];
        if(!cell.tetrahedron && (!cell.wedge || outer == 2) && Independent(data,outer)) {
          std::vector<unsigned char> dependencies = active;
          for(unsigned n = 0; n < data.powers.size(); ++n) {
            unsigned powers[3] = {data.powers[n][0],data.powers[n][1],data.powers[n][2]};
            powers[outer] = 0;
            for(unsigned pair = 0; pair < 2; ++pair) if(active[pair*data.powers.size()+n]) dependencies[pair*data.powers.size()+HexMomentIndex(powers[0],powers[1],powers[2])] = 1;
          }
          Sample(data,cell,outer,0,dependencies,values,errors,data.domainVolume/2);
          const std::vector<long double> source = values;
          const std::vector<long double> sourceError = errors;
          for(unsigned n = 0; n < data.powers.size(); ++n) {
            unsigned powers[3] = {data.powers[n][0],data.powers[n][1],data.powers[n][2]};
            const long double factor = IntegralPower(0,1,powers[outer]);
            powers[outer] = 0;
            const unsigned index = HexMomentIndex(powers[0],powers[1],powers[2]);
            for(unsigned pair = 0; pair < 2; ++pair) {
              values[pair*data.powers.size()+n] = factor*source[pair*data.powers.size()+index];
              errors[pair*data.powers.size()+n] = std::abs(factor)*sourceError[pair*data.powers.size()+index];
            }
          }
          ++data.accepted;
        }
        else {
          const std::vector<EndpointProjectionEvent>& events = data.projection->Events(*data.prepared,outer,inner < 3 ? inner : data.preferredInner,inner < 3,Statistics().criticalSearches,Statistics().eventBuilds);
          const long double budget = data.domainVolume/(events.size()-1U);
          OuterWorkForecast forecast;
          std::vector<std::pair<OuterInterval,long double>> intervals;
          if(forecastEnabled) intervals.reserve(events.size());
          for(unsigned n = 1; n < events.size(); ++n) {
            const long double left = events[n-1U].point;
            const long double right = events[n].point;
            if(!(right > left)) continue;
            const std::vector<OuterInterval> plan = OuterIntervalQuadrature::Plan(left,right,events[n-1U].exponent,events[n].exponent,3,true,true,events[n-1U].logarithmic,events[n].logarithmic);
            for(const OuterInterval& interval : plan) {
              if(forecastEnabled) {
                intervals.emplace_back(interval,budget/plan.size());
                forecast.pendingSlices[OuterWorkForecast::RuleType(interval,interval.logarithmic)] += PanelSlices(data,interval);
              }
              else Adaptive(data,cell,outer,interval,budget/plan.size(),active,values,errors,nullptr);
            }
          }
          if(bounded != nullptr) {
            forecast.hex = bounded;
            forecast.firstPlan = bounded->firstPlanSlices == 0;
            if(forecast.firstPlan) { bounded->firstPlanSlices = forecast.PendingSlices(); bounded->firstPlan = forecast.pendingSlices; }
          }
          for(const std::pair<OuterInterval,long double>& entry : intervals) Adaptive(data,cell,outer,entry.first,entry.second,active,values,errors,&forecast);
        }
        KeepBestQuadrature(values,errors,active,best,bestErrors);
        available = true;
        if(QuadratureWarningCount() != previousWarnings && hasAlternative) continue;
        const bool certified = QuadratureWarningCount() == previousWarnings;
        for(unsigned n = 0; n < total.size(); ++n) if(active[n]) { total[n] += certified ? values[n] : best[n]; totalErrors[n] += certified ? errors[n] : bestErrors[n]; }
        return;
      }
      // A prediction defers the axis once so it can finish if every alternative fails.
      catch(const PredictedBudgetExhaustion&) { axes.push_back(outer); }
      catch(const QuadratureAccuracyRetry& error) { if(bounded != nullptr) throw HexAdaptiveLimitReached(); failure = std::runtime_error(error.what()); accuracyFailure = true; if(accuracyOuter >= 3) accuracyOuter = outer; }
      catch(const OuterQuadratureResolutionError& error) { if(bounded != nullptr) throw HexAdaptiveLimitReached(); failure = std::runtime_error(error.what()); accuracyFailure = true; if(accuracyOuter >= 3) accuracyOuter = outer; }
      catch(const std::runtime_error& error) { if(bounded != nullptr) throw HexAdaptiveLimitReached(); failure = std::runtime_error(error.what()); if(!hasAlternative && data.RemainingEvaluations() == 0 && !available && !accuracyFailure) throw; }
    }
    if(accuracyFailure && !data.retainUncertified) {
      const unsigned previousOuter = data.preferredOuter;
      data.retainUncertified = true;
      data.preferredOuter = accuracyOuter;
      if(chooseShared) cell.shared->outer = accuracyOuter;
      try { IntegrateParent(data,cell,total,totalErrors); }
      catch(...) { data.retainUncertified = false; data.preferredOuter = previousOuter; throw; }
      data.retainUncertified = false;
      data.preferredOuter = previousOuter;
      return;
    }
    if(available) {
      std::vector<unsigned char> remaining = active;
      RetainUncertifiedQuadrature("3D projection",std::string("alternative projections failed; ")+failure.what(),best,bestErrors,data.absoluteH*data.domainVolume,data.absoluteD*data.domainVolume,data.relative,remaining,total,totalErrors);
      return;
    }
    throw failure;
  }

  static void Integrate(SurfaceEndpointData& data, bool tetrahedron, std::vector<long double>& values, std::vector<long double>& errors, SharedSurfaceSlices* shared = nullptr) {
    QuadratureWarningScope warningScope("3D endpoint integration");
    data.quadratureRules.Validate();
    data.activeOuter = 3;
    const unsigned count = (data.degree+1U)*(data.degree+2U)*(data.degree+3U)/6U;
    if(data.powers.size() != count) {
      data.powers.resize(count);
      for(unsigned i = 0; i <= data.degree; ++i) for(unsigned j = 0; j <= data.degree-i; ++j) for(unsigned k = 0; k <= data.degree-i-j; ++k) data.powers[HexMomentIndex(i,j,k)] = {i,j,k};
    }
    SurfaceEndpointDomain cell;
    cell.shared = shared;
    cell.tetrahedron = tetrahedron;
    cell.wedge = data.wedge;
    cell.vertices = tetrahedron ? std::vector<std::array<long double,3>>{{0,0,0},{1,0,0},{0,1,0},{0,0,1}} : (data.wedge ? std::vector<std::array<long double,3>>{{0,0,0},{1,1,1}} : std::vector<std::array<long double,3>>{{0,0,0},{1,1,1}});
    values.assign(2U*count,0.0L);
    errors.assign(2U*count,0.0L);
    long double norm = 0.0L;
    for(long double value : data.prepared->GetNormalizedPowerCoefficients()) norm += std::abs(value);
    if(norm == 0.0L) {
      if(data.computeDelta) throw std::domain_error("The delta of an identically zero 3D field is undefined.");
      const std::vector<unsigned char> active(2U*count,1);
      Full(data,cell,values,errors,active,0.5L);
      return;
    }
    const long double absoluteH = data.absoluteH;
    const long double absoluteD = data.absoluteD;
    const long double relative = data.relative;
    data.domainVolume = Volume(cell);
    data.requested.assign(2U*count,1);
    if(!data.computePositive) std::fill(data.requested.begin(),data.requested.begin()+count,0);
    if(!data.computeDelta) std::fill(data.requested.begin()+count,data.requested.end(),0);
    std::vector<long double> best(2U*count,std::numeric_limits<long double>::quiet_NaN());
    std::vector<long double> bestErrors(2U*count,std::numeric_limits<long double>::infinity());
    long double budgetFactor = 1.0L;
    unsigned costlyOuter = 3;
    for(unsigned pass = 0; pass < 8; ++pass) {
      data.absoluteH = budgetFactor*absoluteH/data.domainVolume;
      data.absoluteD = budgetFactor*absoluteD/data.domainVolume;
      data.relative = budgetFactor*relative;
      std::vector<long double> passValues(2U*count,0.0L);
      std::vector<long double> passErrors(2U*count,0.0L);
      ++Statistics().integrationPasses;
      IntegrateParent(data,cell,passValues,passErrors,costlyOuter);
      KeepBestQuadrature(passValues,passErrors,data.requested,best,bestErrors);
      long double worst = 0.0L;
      bool remaining = false;
      for(unsigned n = 0; n < values.size(); ++n) if(data.requested[n]) {
        if(!std::isfinite(passValues[n])) throw std::runtime_error("A 3D graph moment is not finite.");
        const long double tolerance = (n < count ? absoluteH : absoluteD)+relative*std::abs(passValues[n]);
        if(passErrors[n] <= 0.9L*tolerance) {
          values[n] = passValues[n];
          errors[n] = passErrors[n];
          data.requested[n] = 0;
        }
        else {
          remaining = true;
          worst = std::max(worst,passErrors[n]/tolerance);
        }
      }
      if(!remaining) {
        data.absoluteH = absoluteH;
        data.absoluteD = absoluteD;
        data.relative = relative;
        data.requested.clear();
        return;
      }
      if(pass == 7 || !std::isfinite(worst) || data.RemainingEvaluations() == 0) {
        RetainUncertifiedQuadrature("3D moments",data.RemainingEvaluations() == 0 ? "evaluation budget exhausted before accumulated tolerance" : "accumulated error exceeds tolerance after selective retries",best,bestErrors,absoluteH,absoluteD,relative,data.requested,values,errors);
        data.absoluteH = absoluteH;
        data.absoluteD = absoluteD;
        data.relative = relative;
        data.requested.clear();
        return;
      }
      // When a signed projection costs more than the remaining budget, retry the unresolved moments on a different axis.
      if(pass == 0 && data.normalComponent >= 0 && data.graphAxis == 3 && data.preferredOuter == 3 && data.outerCounts[0]+data.outerCounts[1]+data.outerCounts[2] == 1 && data.RemainingEvaluations() < data.maximumEvaluations-data.RemainingEvaluations()) {
        for(unsigned axis = 0; axis < 3; ++axis) if(data.outerCounts[axis] != 0) costlyOuter = axis;
      }
      else budgetFactor /= std::max(2.0L,2.0L*worst);
    }
  }

  static void Compare(SurfaceEndpointData& data, bool tetrahedron, const std::vector<long double>& values, std::vector<long double>& errors, SharedSurfaceSlices* shared = nullptr) {
    QuadratureWarningScope warningScope("Independent 3D validation");
    SurfaceEndpointData independent = data;
    independent.evaluations = independent.accepted = 0;
    const unsigned outer = data.activeOuter < 3 ? data.activeOuter : 0U;
    independent.preferredOuter = (outer+1U)%3U;
    if(independent.preferredOuter == data.graphAxis) independent.preferredOuter = (outer+2U)%3U;
    std::vector<long double> second;
    std::vector<long double> secondErrors;
    try { Integrate(independent,tetrahedron,second,secondErrors,shared); }
    catch(const std::runtime_error& error) { WarnQuadrature("Independent 3D validation",std::string("validation unavailable: ")+error.what(),0,std::numeric_limits<long double>::infinity(),data.absoluteD); data.evaluations += independent.evaluations; return; }
    for(unsigned n = 0; n < values.size(); ++n) {
      errors[n] += secondErrors[n]+std::abs(values[n]-second[n]);
      if(errors[n] > (n < values.size()/2U ? data.absoluteH : data.absoluteD)+data.relative*std::abs(values[n])) WarnQuadrature("Independent 3D validation","endpoint projections disagree",n,errors[n],(n < values.size()/2U ? data.absoluteH : data.absoluteD)+data.relative*std::abs(values[n]));
    }
    data.evaluations += independent.evaluations;
  }


};

}



#endif
