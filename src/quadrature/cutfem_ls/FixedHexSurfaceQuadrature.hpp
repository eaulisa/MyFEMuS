#ifndef FEMUS_FIXED_HEX_SURFACE_QUADRATURE_HPP
#define FEMUS_FIXED_HEX_SURFACE_QUADRATURE_HPP

#include "CutFemPreparedMoments.hpp"

namespace FELevelSetMoments {

class FixedHexSurfaceQuadrature {
  static LineIntegration::FullStripRule BuildRule(unsigned order) {
    LineIntegration::FullStripRule rule;
    LineIntegration::GaussRule(order,rule.points,rule.weights);
    return rule;
  }

  template<unsigned degree> static long double VolumeShare(const std::array<std::array<long double,3>,3>& gradient, unsigned axis, long double t) {
    std::array<long double,3> squared;
    for(unsigned d = 0; d < 3; ++d) {
      const long double g = degree == 0 ? gradient[d][0] : (degree == 1 ? gradient[d][0]+t*gradient[d][1] : gradient[d][0]+t*(gradient[d][1]+t*gradient[d][2]));
      squared[d] = g*g;
    }
    const long double sum = squared[0]+squared[1]+squared[2];
    return sum > 0 ? squared[axis]/sum : 1.0L/3;
  }

  static const LineIntegration::FullStripRule& VolumeRule() { static const LineIntegration::FullStripRule rule = BuildRule(64); return rule; }

  template<unsigned degree> static void VolumeInterval(long double a, long double b, long double phase, unsigned axis, const std::array<std::array<long double,3>,3>& gradient, std::vector<long double>& moments) {
    const LineIntegration::FullStripRule& rule = VolumeRule();
    const long double length = b-a, width = phase*length;
    const long double constant = degree == 0 ? VolumeShare<0>(gradient,axis,0) : 0;
    for(unsigned j = 0; j < rule.points.size(); ++j) {
      const long double t = a+length*rule.points[j];
      long double weight = (width*rule.weights[j])*(degree == 0 ? constant : VolumeShare<degree>(gradient,axis,t));
      for(long double& moment : moments) { moment += weight; weight *= t; }
    }
  }

  static PhysicalSurfaceMetric AffineMetric(const std::array<long double,9>& cofactor, const std::array<long double,3>& gradient) {
    PhysicalSurfaceMetric metric;
    for(unsigned component = 0; component < 3; ++component) {
      const long double* row = cofactor.data()+3*component;
      metric.gradient[component] = row[0]*gradient[0]+row[1]*gradient[1]+row[2]*gradient[2];
    }
    metric.norm = std::hypot(std::hypot(metric.gradient[0],metric.gradient[1]),metric.gradient[2]);
    metric.CheckRegular();
    return metric;
  }

  template<unsigned blocks> static bool Fiber(SurfaceSlice& slice, unsigned axis, unsigned localAxis, long double transverse, long double measureScale, const std::array<const long double*,3>& plane, const std::array<long double,9>* constantCofactor, std::vector<long double>& point, std::vector<long double>& volume, std::vector<std::array<long double,blocks>>& line, HexFallbackWork& work, bool computeVolume) {
    CutFemLevelSetData::LineAnalysis cut;
    slice.field.AnalyzeLocalFiber(localAxis,transverse,cut);
    if(cut.identicallyZero) { cut.positiveIntervalCount = 1; cut.positiveIntervals[0] = {0,1}; }
    if((!computeVolume || cut.positiveIntervalCount == 0) && cut.rootCount == 0) return false;
    std::fill(line.begin(),line.end(),std::array<long double,blocks>{});
    std::array<std::array<long double,3>,3> fiberGradient;
    const bool haveVolume = computeVolume && cut.positiveIntervalCount != 0;
    if(haveVolume) {
      for(unsigned d = 0; d < 3; ++d) for(unsigned k = 0; k < 3; ++k) {
        const unsigned start = localAxis == 0 ? 3*k : k, stride = localAxis == 0 ? 1 : 3;
        const long double* p = plane[d]+start;
        fiberGradient[d][k] = p[0]+transverse*(p[stride]+transverse*p[2*stride]);
      }
      std::fill(volume.begin(),volume.end(),0.0L);
      const bool quadratic = fiberGradient[0][2] != 0 || fiberGradient[1][2] != 0 || fiberGradient[2][2] != 0;
      const bool linear = fiberGradient[0][1] != 0 || fiberGradient[1][1] != 0 || fiberGradient[2][1] != 0;
      const long double phase = cut.identicallyZero ? 0.5L : 1.0L;
      for(unsigned i = 0; i < cut.positiveIntervalCount; ++i) {
        const std::array<long double,2>& interval = cut.positiveIntervals[i];
        if(quadratic) VolumeInterval<2>(interval[0],interval[1],phase,axis,fiberGradient,volume);
        else if(linear) VolumeInterval<1>(interval[0],interval[1],phase,axis,fiberGradient,volume);
        else VolumeInterval<0>(interval[0],interval[1],phase,axis,fiberGradient,volume);
      }
      work.volumePoints += 64U*cut.positiveIntervalCount;
      for(unsigned k = 0; k < line.size(); ++k) line[k][0] = volume[k];
    }
    point[1-localAxis] = transverse;
    for(unsigned r = 0; r < cut.rootCount; ++r) {
      const CutFemLevelSetData::LineRoot& root = cut.roots[r];
      if(root.multiplicity != 1 || root.derivative == 0) continue;
      point[localAxis] = root.coordinate;
      std::array<long double,3> gradient;
      if(haveVolume && localAxis == 0) for(unsigned d = 0; d < 3; ++d) gradient[d] = fiberGradient[d][0]+root.coordinate*(fiberGradient[d][1]+root.coordinate*fiberGradient[d][2]);
      else slice.field.GetRootGradient(point,gradient);
      const PhysicalSurfaceMetric metric = constantCofactor ? AffineMetric(*constantCofactor,gradient) : slice.plane.EvaluateMetric(localAxis == 0 ? 2U : 1U,transverse,root.coordinate);
      gradient[axis] = root.derivative;
      const long double squared = gradient[0]*gradient[0]+gradient[1]*gradient[1]+gradient[2]*gradient[2];
      // The three charts form a partition of unity with weights (d_i G)^2 / |grad G|^2.
      const long double factor = (root.boundary == 0 ? 1.0L : 0.5L)*std::abs(root.derivative)/squared/metric.norm;
      long double power = 1;
      for(unsigned k = 0; k < line.size(); ++k) {
        const long double weight = factor*power;
        if(blocks != 4) line[k][1] += measureScale*weight;
        constexpr unsigned firstNormal = blocks == 4 ? 1 : 2;
        for(unsigned component = firstNormal; component < blocks; ++component) line[k][component] += weight*metric.gradient[component-firstNormal];
        power *= root.coordinate;
      }
    }
    return true;
  }

public:
  template<unsigned blocks> static void Integrate(const CutFemLevelSetData& field, const std::vector<std::vector<double>>& coordinates, unsigned degree, PreparedMomentWorkspace& workspace, std::vector<std::array<long double,blocks>>& moments, HexFallbackWork& work, std::vector<long double>& powers, bool computeVolume) {
    static_assert(blocks == 2 || blocks == 4 || blocks == 5,"Unsupported HEX surface moment set.");
    const LineIntegration::FullStripRule& rule = TransverseRule();
    const unsigned size = degree+1;
    const long double measureScale = field.GetUnitToReferenceMeasureScale();
    PrepareMetric(field,coordinates,workspace,false);
    const std::array<long double,9>* constantCofactor = workspace.affineGeometry ? &workspace.constantCofactor : nullptr;
    moments.assign(size*(size+1)*(size+2)/6,{});
    std::vector<std::array<long double,blocks>> line(size), layer(size*size);
    std::vector<long double> point(2), volume(size);
    if(powers.size() != rule.points.size()*size) {
      powers.resize(rule.points.size()*size);
      for(unsigned i = 0; i < rule.points.size(); ++i) {
        powers[i*size] = rule.weights[i];
        for(unsigned k = 1; k < size; ++k) powers[i*size+k] = rule.points[i]*powers[i*size+k-1];
      }
    }
    SurfaceSlice slice;
    for(unsigned axis = 0; axis < 3; ++axis) {
      unsigned outer, middle;
      Hex27OtherAxes(axis,outer,middle);
      const unsigned localAxis = axis < middle ? 0 : 1;
      for(unsigned i = 0; i < rule.points.size(); ++i) {
        field.Restrict(outer,rule.points[i],slice.field,true);
        if(!constantCofactor) {
          field.RestrictComponents(outer,rule.points[i],workspace.metricDegree,workspace.metric,slice.metric);
          slice.plane.Bind(slice.field,field.GetNormalizationScale(),true,true,-1,&slice.metric,workspace.metricDegree,nullptr);
        }
        std::array<const long double*,3> plane;
        if(computeVolume) for(unsigned d = 0; d < 3; ++d) plane[d] = slice.field.GetRootDerivativeCoefficients(d).data();
        std::fill(layer.begin(),layer.end(),std::array<long double,blocks>{});
        for(unsigned j = 0; j < rule.points.size(); ++j) {
          ++work.fixedFibers;
          if(!Fiber<blocks>(slice,axis,localAxis,rule.points[j],measureScale,plane,constantCofactor,point,volume,line,work,computeVolume)) continue;
          for(unsigned b = 0; b < size; ++b) for(unsigned c = 0; c < size-b; ++c) for(unsigned w = 0; w < blocks; ++w) layer[b*size+c][w] += powers[j*size+b]*line[c][w];
        }
        std::array<unsigned,3> exponents;
        for(unsigned a = 0; a < size; ++a) for(unsigned b = 0; b < size-a; ++b) for(unsigned c = 0; c < size-a-b; ++c) {
          exponents[outer] = a;
          exponents[middle] = b;
          exponents[axis] = c;
          std::array<long double,blocks>& result = moments[HexMomentIndex(exponents[0],exponents[1],exponents[2])];
          for(unsigned w = 0; w < blocks; ++w) result[w] += powers[i*size+a]*layer[b*size+c][w];
        }
      }
    }
  }

private:
  static const LineIntegration::FullStripRule& TransverseRule() { static const LineIntegration::FullStripRule rule = BuildRule(128); return rule; }
};

}

#endif
