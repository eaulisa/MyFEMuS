#ifndef FEMUS_OUTER_INTERVAL_QUADRATURE_HPP
#define FEMUS_OUTER_INTERVAL_QUADRATURE_HPP

#include "FELevelSetMoments.hpp"
#include <array>
#include "GaussKronrodRules.hpp"

namespace FELevelSetMoments {

struct SpatialFallbackWork {
  unsigned axis = 3;
  unsigned evaluations = 0;
  double projectedWork = 0;
  bool usedFixedRule = false;
  unsigned fixedFibers = 0;
  unsigned volumePoints = 0;
};

struct HexFallbackWork : SpatialFallbackWork {};

struct SpatialAdaptiveLimitReached {};

class SpatialAdaptiveBudget {
public:
  SpatialAdaptiveBudget(SpatialFallbackWork& result, unsigned maximum) : work(result), limit(maximum), previous(Active()) { Active() = this; }
  ~SpatialAdaptiveBudget() { Active() = previous; }
  SpatialAdaptiveBudget(const SpatialAdaptiveBudget&) = delete;
  SpatialAdaptiveBudget& operator=(const SpatialAdaptiveBudget&) = delete;

  static void Charge() {
    SpatialAdaptiveBudget* budget = Active();
    if(budget == nullptr) return;
    unsigned& used = budget->work.evaluations;
    if(used == budget->limit) throw SpatialAdaptiveLimitReached();
    ++used;
  }

  static SpatialAdaptiveBudget*& Active() { static thread_local SpatialAdaptiveBudget* budget = nullptr; return budget; }
  unsigned Used() const { return work.evaluations; }
  unsigned& Axis() { return work.axis; }
  void CheckRemaining(double remaining) {
    const double estimate = Used()+remaining;
    if(estimate > limit) { work.projectedWork = estimate; throw SpatialAdaptiveLimitReached(); }
  }
private:
  SpatialFallbackWork& work;
  const unsigned limit;
  SpatialAdaptiveBudget* previous;
};

class OuterQuadratureResolutionError : public std::runtime_error {
public:
  explicit OuterQuadratureResolutionError(const std::string& message) : std::runtime_error(message) {}
};

struct PredictedBudgetExhaustion : public QuadratureAccuracyRetry {
  PredictedBudgetExhaustion() : QuadratureAccuracyRetry("3D projection: remaining slices are predicted to exceed the evaluation budget") {}
};

struct OuterIntervalStatistics {
  unsigned long long regularPanels = 0;
  unsigned long long transformedPanels = 0;
  unsigned long long logarithmicPanels = 0;
  unsigned long long emergency15 = 0;
  unsigned long long emergency7 = 0;
  unsigned long long emergency3 = 0;
  unsigned long long subdivisions = 0;
  unsigned long long coordinateCollapses = 0;
  unsigned long long resolutionLimits = 0;
  unsigned long long childResolutionFailures = 0;
  unsigned long long predictedBudgetRetries = 0;
  unsigned long long regularIntervals = 0;
  unsigned long long oneSingularIntervals = 0;
  unsigned long long twoSingularIntervals = 0;
  unsigned long long higherOrderMaps = 0;
  unsigned long long samples = 0;
  unsigned long long precisionSamples = 0;
  unsigned long long reusedPanels = 0;
  unsigned long long acceptedMoments = 0;
  unsigned long long skippedMoments = 0;
  std::array<unsigned long long,15> regularRulePanels = {};
  std::array<unsigned long long,15> transformedRulePanels = {};
  std::array<unsigned long long,15> emergencyRulePanels = {};
};

struct OuterInterval {
  long double left = 0;
  long double right = 1;
  long double endpoint = 0;
  long double delta = 0;
  int mapping = 0;
  unsigned exponent = 1;
  bool exactEndpoint = true;
  bool logarithmic = false;
  long double linearFraction = 0;
};

struct OuterWorkForecast {
  std::array<unsigned,3> pendingSlices = {};
  std::array<unsigned,3> sampledSlices = {};
  std::array<unsigned long long,3> sampledWork = {};
  SpatialAdaptiveBudget* budget = nullptr;
  unsigned observedSlices = 0;
  unsigned long long observedWork = 0;

  unsigned PendingSlices() const { return pendingSlices[0]+pendingSlices[1]+pendingSlices[2]; }
  void ObserveSlice(unsigned cost, unsigned remainingPanelSlices, double pendingSiblingWork) {
    observedWork += cost;
    ++observedSlices;
    if(observedSlices < 8) return;
    const double rate = static_cast<double>(observedWork)/observedSlices;
    budget->CheckRemaining((remainingPanelSlices+PendingSlices())*rate+pendingSiblingWork);
  }

  static unsigned RuleType(const OuterInterval& interval, bool logarithmic) { return logarithmic ? 2U : static_cast<unsigned>(interval.mapping != 0); }

  double PendingWork() const {
    double work = 0;
    for(unsigned i = 0; i < pendingSlices.size(); ++i) work += pendingSlices[i]*(sampledSlices[i] ? static_cast<double>(sampledWork[i])/sampledSlices[i] : 1.0);
    return work;
  }
};

struct OuterIntervalPoint {
  long double parameter = 0;
  long double coordinate = 0;
  long double offset = 0;
  long double jacobian = 1;
  bool precisionProbe = false;
};

// Blocks hold the volume, tangential and three signed-normal embedded estimates on one planar panel.
struct SharedSurfacePanel {
  unsigned storedDegree = 0;
  unsigned moments = 0;
  unsigned blocks = 0;
  std::vector<long double> values, errors;
  std::vector<SharedSurfacePanel> children;

  bool Covers(unsigned count, unsigned required) const { return moments >= count && (blocks & required) == required; }

  void Read(unsigned degree, unsigned block, const std::vector<unsigned char>& active, std::vector<long double>& result, std::vector<long double>& error) const {
    const unsigned count = active.size()/2;
    result.assign(active.size(),0);
    error.assign(active.size(),0);
    unsigned source = 0, target = 0;
    for(unsigned i = 0; i <= degree; ++i) {
      for(unsigned j = 0; j <= degree-i; ++j, ++target) {
        if(active[target]) { result[target] = values[source+j]; error[target] = errors[source+j]; }
        if(active[count+target]) { result[count+target] = values[block*moments+source+j]; error[count+target] = errors[block*moments+source+j]; }
      }
      source += storedDegree+1-i;
    }
  }
};

class OuterIntervalQuadrature {
public:
  static OuterIntervalStatistics& Statistics(unsigned dimension) {
    static thread_local std::array<OuterIntervalStatistics,2> data;
    return data[dimension-2U];
  }

  static std::vector<OuterInterval> Plan(long double left, long double right, unsigned leftExponent, unsigned rightExponent, unsigned dimension, bool leftExact = true, bool rightExact = true, bool leftLog = false, bool rightLog = false) {
    if(!(right > left) || leftExponent == 0 || rightExponent == 0) throw std::invalid_argument("Invalid outer integration interval.");
    std::vector<OuterInterval> result;
    const bool leftSingular = leftExponent > 1 || leftLog;
    const bool rightSingular = rightExponent > 1 || rightLog;
    if(!leftSingular && !rightSingular) {
      ++Statistics(dimension).regularIntervals;
      result.push_back({left,right,0,0,0,1,true});
    }
    else if(leftSingular && rightSingular) {
      ++Statistics(dimension).twoSingularIntervals;
      const long double middle = left+0.5L*(right-left);
      if(!(middle > left && middle < right)) throw OuterQuadratureResolutionError("An outer midpoint is below coordinate resolution.");
      result.push_back({left,middle,left,middle-left,1,leftExponent,leftExact,leftLog});
      result.push_back({middle,right,right,right-middle,-1,rightExponent,rightExact,rightLog});
    }
    else {
      ++Statistics(dimension).oneSingularIntervals;
      result.push_back({left,right,leftSingular ? left : right,right-left,leftSingular ? 1 : -1,leftSingular ? leftExponent : rightExponent,leftSingular ? leftExact : rightExact,leftSingular ? leftLog : rightLog});
    }
    for(unsigned i = 0; i < result.size(); ++i) if(result[i].exponent > 2) ++Statistics(dimension).higherOrderMaps;
    return result;
  }

  static OuterIntervalPoint Point(const OuterInterval& interval, long double parameter, long double* parameterJacobian = nullptr) {
    OuterIntervalPoint result;
    if(parameterJacobian != nullptr) *parameterJacobian = 1;
    if(interval.linearFraction > 0) {
      // The existing fold sampler uses t, where t² = c*s + (1-c)*s², and the quadrature weights absorb dt/ds.
      const long double linear = interval.linearFraction;
      const long double t = std::sqrt(parameter*std::fma(1-linear,parameter,linear));
      if(parameterJacobian != nullptr) *parameterJacobian = std::fma(2*(1-linear),parameter,linear)/(2*t);
      parameter = t;
    }
    result.parameter = parameter;
    result.coordinate = parameter;
    if(interval.mapping != 0) {
      const long double power = ReferencePower(parameter,interval.exponent);
      result.offset = interval.mapping*interval.delta*power;
      result.coordinate = std::fma(interval.mapping*interval.delta,power,interval.endpoint);
      result.jacobian = interval.exponent*interval.delta*ReferencePower(parameter,interval.exponent-1U);
    }
    return result;
  }

  static bool Resolved(const GaussKronrodRule& rule, const OuterInterval& interval, long double left, long double right) {
    if(interval.mapping == 0) return true;
    const long double parameter = left+0.5L*(right-left)-0.5L*(right-left)*rule.nodes[rule.size-1U];
    return Point(interval,parameter).coordinate != interval.endpoint;
  }

  template<unsigned Rule> static bool Resolved(const OuterInterval& interval, long double left, long double right) {
    return Resolved(GaussKronrodRules::Get(Rule),interval,left,right);
  }

  static bool Accept(const std::vector<long double>& values, const std::vector<long double>& errors, long double absoluteH, long double absoluteD, long double relative, std::vector<unsigned char>& active, std::vector<long double>& total, std::vector<long double>& totalErrors, unsigned dimension) {
    bool remaining = false;
    const unsigned count = active.size()/2U;
    for(unsigned n = 0; n < active.size(); ++n) {
      if(!active[n]) continue;
      const long double tolerance = (n < count ? absoluteH : absoluteD)+relative*std::abs(values[n]);
      if(std::isfinite(values[n]) && std::isfinite(errors[n]) && errors[n] >= 0 && errors[n] <= tolerance) {
        total[n] += values[n];
        totalErrors[n] += errors[n];
        active[n] = 0;
        ++Statistics(dimension).acceptedMoments;
      }
      else remaining = true;
    }
    return remaining;
  }

  // Each N-point generalized Gaussian rule integrates s^j and s^j log(s) for 0 <= j < N.
  static void LogarithmicNode(unsigned q, long double& node, long double& high, long double& low) {
    static const long double nodes12[12] = {0.00024528426497722221448699975364L,0.0035936980202136915849531808244L,0.017122925951596143704174347792L,0.050205612323188193845736701921L,0.11152358555736256442181045099L,0.20600300290512397587524959333L,0.33246269751360654009736754895L,0.48260670096593194254850303693L,0.64167947012399285898633423564L,0.79070908718335540686639989802L,0.90988382876556259211966274602L,0.98234793771576195102214189122L};
    static const long double weights12[12] = {0.00093319988306714280630974348029L,0.0069774959151437159855304516682L,0.021694689021998533977157173992L,0.045970694395591124692663622762L,0.077527038695831784588421352718L,0.11125251818373960682631313807L,0.14027310600858333322922726974L,0.15751713008682962755415164872L,0.1574083422236489759715520806L,0.13728383271778585858603137209L,0.098196695474189500678766421273L,0.044965257393590795103875724885L};
    static const long double nodes8[8] = {0.0010906939419218228941651118953L,0.015440653546374090356548031297L,0.069434862100702155896068201837L,0.18744324425543703147418501398L,0.37330442134309300687742241961L,0.60049401369939721600757270345L,0.81687733973466662645996840428L,0.96283975926944796797672939381L};
    static const long double weights8[8] = {0.0041243011851983430198567327779L,0.029270379674687296116079634595L,0.083114067453170003569599344954L,0.15372167034228774045046056969L,0.21349760952226085537723210057L,0.23187027244357504563899737162L,0.19053623904036773900755846964L,0.093865460338452976820215776151L};
    if(q < 12) { node = nodes12[q]; high = weights12[q]; low = 0; }
    else { node = nodes8[q-12]; high = 0; low = weights8[q-12]; }
  }

  template<class Context> static bool Panel(const GaussKronrodRule& rule, Context& context, void (*sample)(Context&, const OuterIntervalPoint&, const std::vector<unsigned char>&, std::vector<long double>&, std::vector<long double>&, long double, long double, long double), const OuterInterval& interval, long double left, long double right, const std::vector<unsigned char>& active, long double absoluteH, long double absoluteD, long double relative, unsigned maximumEvaluations, unsigned& evaluations, unsigned dimension, bool precisionCheck, bool logarithmic, std::vector<long double>& values, std::vector<long double>& errors, OuterWorkForecast* forecast = nullptr, double pendingSiblingWork = 0) {
    const unsigned long long previousWarnings = QuadratureWarningCount();
    const long double middle = left+0.5L*(right-left);
    const long double half = 0.5L*(right-left);
    long double physicalWidth = right-left;
    if(interval.linearFraction > 0) physicalWidth = interval.delta*(right-left)*(interval.linearFraction+(1-interval.linearFraction)*(right+left));
    else if(interval.mapping != 0) physicalWidth = interval.delta*(ReferencePower(right,interval.exponent)-ReferencePower(left,interval.exponent));
    values.assign(active.size(),0);
    errors.assign(active.size(),0);
    std::vector<long double> low(active.size(),0);
    std::vector<long double> norm(active.size(),0);
    std::vector<long double> value, error, adjacentValue, adjacentError;
    const long double sampleAbsoluteH = absoluteH/physicalWidth, sampleAbsoluteD = absoluteD/physicalWidth;
    std::vector<std::array<unsigned,2>> spans;
    unsigned skipped = 0;
    for(unsigned n = 0; n < active.size();) {
      if(!active[n]) { ++n; ++skipped; continue; }
      const unsigned first = n;
      while(n < active.size() && active[n]) ++n;
      spans.push_back({first,n});
    }
    const unsigned size = logarithmic ? 20 : rule.size;
    unsigned remainingSlices = logarithmic ? 20U : rule.kronrod;
    for(unsigned q = 0; q < size; ++q) for(unsigned side = 0; side < (logarithmic || q == 0 ? 1U : 2U); ++side) {
      long double parameter, weight, gaussWeight;
      if(logarithmic) { LogarithmicNode(q,parameter,weight,gaussWeight); parameter *= right; weight *= right; gaussWeight *= right; }
      else {
        parameter = middle+(side == 0 ? -half : half)*rule.nodes[q];
        weight = half*rule.weights[q];
        gaussWeight = q%2U == (rule.gauss%2U == 0 ? 1U : 0U) ? half*rule.gaussWeights[q/2U] : 0;
      }
      long double parameterJacobian;
      const OuterIntervalPoint point = Point(interval,parameter,&parameterJacobian);
      if(interval.mapping != 0 && point.coordinate == interval.endpoint) throw OuterQuadratureResolutionError("A transformed outer point collapsed onto its endpoint.");
      if(interval.linearFraction > 0) {
        weight *= parameterJacobian;
        gaussWeight *= parameterJacobian;
      }
      value.clear();
      error.clear();
      ++Statistics(dimension).samples;
      const unsigned paid = forecast == nullptr ? 0 : forecast->budget->Used();
      sample(context,point,active,value,error,sampleAbsoluteH,sampleAbsoluteD,relative);
      if(forecast != nullptr) forecast->ObserveSlice(forecast->budget->Used()-paid,--remainingSlices,pendingSiblingWork);
      if(precisionCheck) {
        OuterIntervalPoint adjacent = point;
        adjacent.precisionProbe = true;
        if(interval.mapping == 0) {
          adjacent.coordinate = std::nextafter(point.coordinate,left);
          if(adjacent.coordinate == left) adjacent.coordinate = std::nextafter(point.coordinate,right);
          adjacent.parameter = adjacent.coordinate;
        }
        else {
          adjacent.coordinate = std::nextafter(point.coordinate,interval.endpoint);
          if(adjacent.coordinate == interval.endpoint) adjacent.coordinate = std::nextafter(point.coordinate,interval.mapping > 0 ? std::numeric_limits<long double>::infinity() : -std::numeric_limits<long double>::infinity());
          adjacent.offset = adjacent.coordinate-interval.endpoint;
          if(adjacent.coordinate == interval.endpoint) throw OuterQuadratureResolutionError("An adjacent outer point collapsed onto its endpoint.");
          adjacent.parameter = std::pow(std::abs(adjacent.offset)/interval.delta,1.0L/interval.exponent);
        }
        adjacentValue.clear();
        adjacentError.clear();
        ++Statistics(dimension).samples;
        ++Statistics(dimension).precisionSamples;
        sample(context,adjacent,active,adjacentValue,adjacentError,sampleAbsoluteH,sampleAbsoluteD,relative);
        if(error.empty()) error.assign(active.size(),0);
        for(const std::array<unsigned,2>& span : spans) for(unsigned n = span[0]; n < span[1]; ++n) error[n] += std::abs(value[n]-adjacentValue[n])+(adjacentError.empty() ? 0 : adjacentError[n]);
      }
      Statistics(dimension).skippedMoments += skipped;
      for(const std::array<unsigned,2>& span : spans) for(unsigned n = span[0]; n < span[1]; ++n) {
        values[n] += weight*value[n];
        low[n] += gaussWeight*value[n];
        norm[n] += weight*std::abs(value[n]);
      }
      if(!error.empty()) for(const std::array<unsigned,2>& span : spans) for(unsigned n = span[0]; n < span[1]; ++n) errors[n] += (logarithmic ? weight+gaussWeight : weight)*error[n];
    }
    for(const std::array<unsigned,2>& span : spans) for(unsigned n = span[0]; n < span[1]; ++n) errors[n] += std::max(std::abs(values[n]-low[n]),256*std::numeric_limits<long double>::epsilon()*norm[n]);
    return QuadratureWarningCount() == previousWarnings;
  }

  template<class Context> static void Adaptive(Context& context, void (*sample)(Context&, const OuterIntervalPoint&, const std::vector<unsigned char>&, std::vector<long double>&, std::vector<long double>&, long double, long double, long double), const OuterInterval& interval, long double left, long double right, long double absoluteH, long double absoluteD, long double relative, unsigned depth, unsigned maximumDepth, unsigned maximumEvaluations, unsigned& evaluations, unsigned& accepted, unsigned dimension, const std::vector<unsigned char>& requested, std::vector<long double>& total, std::vector<long double>& totalErrors, const OuterQuadratureRules& rules = OuterQuadratureRules(), SharedSurfacePanel* shared = nullptr, unsigned degree = 0, unsigned block = 0, unsigned surfaceBlocks = 0, OuterWorkForecast* forecast = nullptr, double pendingSiblingWork = 0) {
    QuadratureWarningScope warningScope(dimension == 2 ? "2D outer quadrature" : "3D outer quadrature");
    // The initial endpoints are equally spaced in the transformed parameter.
    if(depth == 0 && dimension == 2 && interval.mapping != 0 && !interval.logarithmic && rules.initialEndpointPanels2D > 1 && maximumDepth > 0) {
      const unsigned panels = maximumDepth == 1 ? 2U : rules.initialEndpointPanels2D;
      const unsigned startDepth = panels == 4 ? 2U : 1U;
      const long double step = (right-left)/panels;
      std::vector<long double> sums = total;
      std::vector<long double> errors = totalErrors;
      unsigned completed = accepted;
      for(unsigned i = 0; i < panels; ++i) {
        const long double sBegin = left+i*step;
        const long double sEnd = i+1 == panels ? right : left+(i+1)*step;
        if(!(sEnd > sBegin)) throw OuterQuadratureResolutionError("An initial 2D endpoint panel is below parameter resolution.");
        SharedSurfacePanel* child = shared;
        for(unsigned level = startDepth; level > 0 && child != nullptr; --level) {
          if(child->children.empty() && surfaceBlocks != 0) child->children.resize(2);
          child = child->children.empty() ? nullptr : &child->children[(i>>(level-1U)) & 1U];
        }
        Adaptive(context,sample,interval,sBegin,sEnd,absoluteH/panels,absoluteD/panels,relative,startDepth,maximumDepth,maximumEvaluations,evaluations,completed,dimension,requested,sums,errors,rules,child,degree,block,surfaceBlocks,forecast,pendingSiblingWork);
      }
      total.swap(sums);
      totalErrors.swap(errors);
      accepted = completed;
      return;
    }
    std::vector<unsigned char> active = requested;
    std::vector<long double> values, errors;
    bool haveEstimate = false;
    const GaussKronrodRule& selected = GaussKronrodRules::Get(rules.Select(dimension,interval.mapping != 0));
    const bool logarithmic = interval.logarithmic && left == 0;
    const unsigned count = active.size()/2;
    const unsigned required = shared == nullptr ? 0U : (1U<<block) | (std::find(active.begin(),active.begin()+count,1) != active.begin()+count ? 1U : 0U);
    const bool cached = shared != nullptr && shared->Covers(count,required);
    const bool budgetLimited = !cached && (evaluations >= maximumEvaluations || maximumEvaluations-evaluations < (logarithmic ? 20U : selected.kronrod));
    const GaussKronrodRule& primary = budgetLimited ? GaussKronrodRules::Get(3) : selected;
    const unsigned panelStart = evaluations;
    const unsigned panelSlices = logarithmic && !budgetLimited ? 20U : primary.kronrod;
    const unsigned ruleType = OuterWorkForecast::RuleType(interval,logarithmic);
    if(forecast != nullptr && depth == 0) forecast->pendingSlices[ruleType] -= logarithmic ? 20U : selected.kronrod;
    bool reduce = interval.mapping != 0 && !Resolved(primary,interval,left,right);
    if(!reduce) {
      if(logarithmic && !budgetLimited) { ++Statistics(dimension).transformedPanels; ++Statistics(dimension).logarithmicPanels; }
      else if(interval.mapping == 0) { ++Statistics(dimension).regularPanels; ++Statistics(dimension).regularRulePanels[primary.index]; }
      else { ++Statistics(dimension).transformedPanels; ++Statistics(dimension).transformedRulePanels[primary.index]; }
      try {
        bool childAccuracy = true;
        if(cached) { shared->Read(degree,block,active,values,errors); ++Statistics(dimension).reusedPanels; }
        else if(shared != nullptr && !budgetLimited && shared->moments <= count && surfaceBlocks != 0) {
          const unsigned blocks = surfaceBlocks | (required & 1U);
          std::vector<unsigned char> batch(5*count,0);
          for(unsigned b = 0; b < 5; ++b) if(blocks & (1U<<b)) std::fill_n(batch.begin()+b*count,count,1);
          shared->blocks = 0;
          childAccuracy = Panel(primary,context,sample,interval,left,right,batch,absoluteH,absoluteD,relative,maximumEvaluations,evaluations,dimension,false,logarithmic,shared->values,shared->errors);
          shared->moments = count;
          shared->storedDegree = degree;
          shared->Read(degree,block,active,values,errors);
          if(childAccuracy) shared->blocks = blocks;
        }
        else childAccuracy = Panel(primary,context,sample,interval,left,right,active,absoluteH,absoluteD,relative,maximumEvaluations,evaluations,dimension,false,logarithmic && !budgetLimited,values,errors,forecast != nullptr && forecast->budget != nullptr ? forecast : nullptr,pendingSiblingWork);
        if(forecast != nullptr && childAccuracy && !budgetLimited) {
          forecast->sampledWork[ruleType] += evaluations-panelStart;
          forecast->sampledSlices[ruleType] += panelSlices;
        }
        if(childAccuracy && !Accept(values,errors,absoluteH,absoluteD,relative,active,total,totalErrors,dimension)) { ++accepted; return; }
        haveEstimate = true;
        if(!childAccuracy) { ++Statistics(dimension).childResolutionFailures; reduce = true; }
      }
      catch(const QuadratureAccuracyRetry&) { ++Statistics(dimension).childResolutionFailures; reduce = true; }
      catch(const OuterQuadratureResolutionError&) { ++Statistics(dimension).childResolutionFailures; reduce = true; }
    }
    std::vector<long double> best(active.size(),std::numeric_limits<long double>::quiet_NaN());
    std::vector<long double> bestErrors(active.size(),std::numeric_limits<long double>::infinity());
    if(haveEstimate) KeepBestQuadrature(values,errors,active,best,bestErrors);
    if(reduce) {
      ++Statistics(dimension).coordinateCollapses;
      for(unsigned lower = primary.gauss/2U; lower > 0; lower /= 2U) {
        const GaussKronrodRule& coarse = GaussKronrodRules::Get(2U*lower+1U);
        if(!Resolved(coarse,interval,left,right)) continue;
        ++Statistics(dimension).emergencyRulePanels[coarse.index];
        if(coarse.kronrod == 15) ++Statistics(dimension).emergency15;
        else if(coarse.kronrod == 7) ++Statistics(dimension).emergency7;
        else if(coarse.kronrod == 3) ++Statistics(dimension).emergency3;
        try { const bool childAccuracy = Panel(coarse,context,sample,interval,left,right,active,absoluteH,absoluteD,relative,maximumEvaluations,evaluations,dimension,true,false,values,errors); KeepBestQuadrature(values,errors,active,best,bestErrors); if(!childAccuracy) { ++Statistics(dimension).childResolutionFailures; continue; } }
        catch(const QuadratureAccuracyRetry&) { ++Statistics(dimension).childResolutionFailures; continue; }
        catch(const OuterQuadratureResolutionError&) { ++Statistics(dimension).childResolutionFailures; continue; }
        if(!Accept(values,errors,absoluteH,absoluteD,relative,active,total,totalErrors,dimension)) { ++accepted; return; }
      }
      ++Statistics(dimension).resolutionLimits;
      for(unsigned n = 0; n < active.size(); ++n) if(active[n] && !std::isfinite(best[n])) throw OuterQuadratureResolutionError("No complete finite outer rule is available at coordinate resolution.");
      RetainUncertifiedQuadrature("Outer quadrature","child quadrature accuracy or coordinate precision prevents the requested tolerance",best,bestErrors,absoluteH,absoluteD,relative,active,total,totalErrors);
      ++accepted;
      return;
    }
    std::vector<unsigned char> precisionLimited(active.size(),0);
    bool pending = false;
    for(unsigned n = 0; n < active.size(); ++n) if(active[n]) {
      if(bestErrors[n] <= 512*std::numeric_limits<long double>::epsilon()*std::abs(best[n])) { precisionLimited[n] = 1; active[n] = 0; }
      else pending = true;
    }
    RetainUncertifiedQuadrature("Outer quadrature","floating-point error floor prevents requested tolerance",best,bestErrors,absoluteH,absoluteD,relative,precisionLimited,total,totalErrors);
    if(!pending) { ++accepted; return; }
    const long double middle = left+0.5L*(right-left);
    if(budgetLimited || evaluations >= maximumEvaluations || depth >= maximumDepth || middle == left || middle == right) {
      const std::string problem = budgetLimited || evaluations >= maximumEvaluations ? "evaluation budget exhausted before tolerance" : (depth >= maximumDepth ? "maximum depth reached before tolerance" : "coordinate precision exhausted before tolerance");
      RetainUncertifiedQuadrature("Outer quadrature",problem,best,bestErrors,absoluteH,absoluteD,relative,active,total,totalErrors);
      ++accepted;
      return;
    }
    double rightWork = 0;
    if(forecast != nullptr) {
      const unsigned panelWork = evaluations-panelStart;
      rightWork = static_cast<double>(panelWork)*selected.kronrod/panelSlices;
      if(forecast->budget != nullptr) forecast->budget->CheckRemaining(panelWork+rightWork+pendingSiblingWork+forecast->PendingWork());
      else if(panelWork+rightWork+pendingSiblingWork+forecast->PendingWork() > maximumEvaluations-evaluations) {
        ++Statistics(dimension).predictedBudgetRetries;
        throw PredictedBudgetExhaustion();
      }
    }
    ++Statistics(dimension).subdivisions;
    const std::vector<long double> savedTotal = total;
    const std::vector<long double> savedErrors = totalErrors;
    const unsigned savedAccepted = accepted;
    try {
      if(shared != nullptr && shared->children.empty() && surfaceBlocks != 0) shared->children.resize(2);
      SharedSurfacePanel* children = shared != nullptr && !shared->children.empty() ? shared->children.data() : nullptr;
      Adaptive(context,sample,interval,left,middle,0.5L*absoluteH,0.5L*absoluteD,relative,depth+1U,maximumDepth,maximumEvaluations,evaluations,accepted,dimension,active,total,totalErrors,rules,children,degree,block,surfaceBlocks,forecast,pendingSiblingWork+rightWork);
      Adaptive(context,sample,interval,middle,right,0.5L*absoluteH,0.5L*absoluteD,relative,depth+1U,maximumDepth,maximumEvaluations,evaluations,accepted,dimension,active,total,totalErrors,rules,children == nullptr ? nullptr : children+1,degree,block,surfaceBlocks,forecast,pendingSiblingWork);
    }
    catch(const OuterQuadratureResolutionError&) {
      for(unsigned n = 0; n < active.size(); ++n) if(active[n]) { total[n] = savedTotal[n]; totalErrors[n] = savedErrors[n]; }
      accepted = savedAccepted+1U;
      RetainUncertifiedQuadrature("Outer quadrature","child coordinate resolution exhausted; retained the complete parent rule",best,bestErrors,absoluteH,absoluteD,relative,active,total,totalErrors);
    }
  }

};

}

#endif
