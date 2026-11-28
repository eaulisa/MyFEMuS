#include "CutFemWeight_LS.hpp"
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <iostream>
#include <chrono>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

void TestFixedHexPolicy(unsigned nodes);
std::vector<double> EnrichHexCut(const std::vector<double>& nodal);

namespace {

const std::array<unsigned,49> recordedElements = {{7325,7691,23611,62600,62639,62641,62648,62749,62928,62932,63591,63641,63797,63950,63955,63957,64113,64118,67379,67540,67750,67908,68935,69421,69428,69490,69491,69612,12972,74158,0,27972,1742,70762,6355,40139,43686,5091,17138,66965,1743,6356,17139,40140,1744,12984,27976,6357,74161}};

std::vector<std::vector<long double>> Hex27MomentRows(const CutFemWeight_LS<double,boost::multiprecision::cpp_bin_float_quad>& rule) {
  std::vector<std::vector<long double>> rows(56,std::vector<long double>(rule.GetGaussQuadraturePointNumber()));
  for(unsigned gp = 0; gp < rule.GetGaussQuadraturePointNumber(); ++gp) {
    std::array<std::array<long double,6>,3> powers;
    for(unsigned d = 0; d < 3; ++d) {
      const long double x = (1.0L+rule.GetGaussCoordinatePointer(d)[gp])/2;
      powers[d][0] = 1;
      for(unsigned n = 1; n <= 5; ++n) powers[d][n] = powers[d][n-1]*x;
    }
    unsigned row = 0;
    for(int degree = 0; degree <= 5; ++degree) for(int i = degree; i >= 0; --i) for(int j = degree-i; j >= 0; --j) rows[row++][gp] = rule.GetGaussWeightPointer()[gp]*powers[0][i]*powers[1][j]*powers[2][degree-i-j]/8;
  }
  return rows;
}

void ReadHexHeader(std::istream& input, unsigned nodes, unsigned element) {
  std::string label;
  unsigned id;
  if(!(input >> label >> id) || label != "HEX"+std::to_string(nodes) || id != element) throw std::runtime_error("Missing HEX"+std::to_string(nodes)+" fixture for element "+std::to_string(element));
}

void ReadHexMoments(std::istream& input, std::vector<std::array<long double,5>>& moments, unsigned element) {
  for(std::array<long double,5>& row : moments) for(long double& value : row) if(!(input >> value) || !std::isfinite(value)) throw std::runtime_error("Invalid reference moment for element "+std::to_string(element));
}


void ReadRecordedHex(std::istream& input, unsigned element, std::vector<double>& psi, std::vector<std::vector<double>>& coordinates, std::vector<std::array<long double,5>>& expected) {
  ReadHexHeader(input,27,element);
  for(unsigned n = 0; n < 27; ++n) if(!(input >> psi[n] >> coordinates[0][n] >> coordinates[1][n] >> coordinates[2][n])) throw std::runtime_error("Invalid nodes for element "+std::to_string(element));
  std::string label;
  if(!(input >> label) || label != "MOMENTS") throw std::runtime_error("Missing moment references for element "+std::to_string(element));
  ReadHexMoments(input,expected,element);
}

void TimeHexCall(unsigned element, unsigned nodes, const std::vector<double>& field, const std::vector<std::vector<double>>& coordinates, bool combined) {
  CutFemWeight_LS<double,boost::multiprecision::cpp_bin_float_quad> rule(HEX,5,"legendre");
  const CutFemLevelSetData data(HEX,field);
  std::vector<double> volume,tangential;
  std::vector<std::vector<double>> normals;
  const unsigned long long warnings = FELevelSetMoments::QuadratureWarningCount();
  const auto start = std::chrono::steady_clock::now();
  if(combined) rule.GetTangentialAndNormalSurfaceWeightsFromLevelSetData(data,coordinates,volume,tangential,normals,1e-8,1e-8);
  else rule.GetTangentialSurfaceWeightsFromLevelSetData(data,coordinates,volume,tangential,1e-8,1e-8);
  const double ms = std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-start).count();
  std::cout << element << ',' << nodes << ',' << field.size() << ',' << (combined ? 5 : 2) << ',' << std::setprecision(9) << ms << ',' << FELevelSetMoments::QuadratureWarningCount()-warnings << '\n';
}

bool MeasureCappedHex(CutFemWeight_LS<double,boost::multiprecision::cpp_bin_float_quad>& rule, unsigned element, unsigned blocks, const std::vector<double>& psi, const std::vector<std::vector<double>>& coordinates, const std::vector<std::vector<long double>>& rows, const std::vector<std::array<long double,5>>& reference, const std::array<long double,3>& fixedErrors, unsigned budget) {
  std::vector<double> volume, tangent;
  std::vector<std::vector<double>> normals;
  rule.SetHexFallback(true,budget);
  rule.ClearCache();
  const unsigned long long warnings = FELevelSetMoments::QuadratureWarningCount();
  const std::chrono::steady_clock::time_point start = std::chrono::steady_clock::now();
  const CutFemLevelSetData field(HEX,psi);
  if(blocks == 5) rule.GetTangentialAndNormalSurfaceWeightsFromLevelSetData(field,coordinates,volume,tangent,normals,1e-8,1e-8);
  else rule.GetTangentialSurfaceWeightsFromLevelSetData(field,coordinates,volume,tangent,1e-8,1e-8);
  const FELevelSetMoments::HexFallbackWork& work = rule.GetLastHexFallbackWork();
  const double ms = std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-start).count();
  if(rule.GetPreparedStatistics().affineGeometryPreparations != rule.GetPreparedStatistics().geometryPreparations) throw std::runtime_error("Expected an affine coordinate map for recorded HEX "+std::to_string(element));
  if(work.evaluations > budget || (work.evaluations > 0 && work.axis >= 3) || (work.projectedWork > 0 && (work.projectedWork <= budget || !work.usedFixedRule))) throw std::runtime_error("Invalid bounded HEX adaptive attempt.");
  if(work.fixedFibers != (work.usedFixedRule ? 49152U : 0U) || work.volumePoints%64 || (!work.usedFixedRule && work.volumePoints)) throw std::runtime_error("Invalid fixed HEX work count.");
  if(budget == 0 && !work.usedFixedRule && field.GetPhase() == 0) throw std::runtime_error("A cut HEX must use the fixed rule at zero budget.");
  if(blocks == 5 && normals.size() != 3) throw std::runtime_error("Missing capped HEX normal weights.");
  std::array<long double,5> worst = {};
  long double relativeTangent = 0, volumeError = 0;
  for(unsigned w = 0; w < blocks; ++w) {
    const std::vector<double>& weights = w == 0 ? volume : (w == 1 ? tangent : normals[w-2]);
    if(weights.size() != rule.GetGaussQuadraturePointNumber()) throw std::runtime_error("Missing capped HEX weights.");
    for(unsigned n = 0; n < rows.size(); ++n) {
      long double value = 0;
      for(unsigned gp = 0; gp < weights.size(); ++gp) value += rows[n][gp]*weights[gp];
      if(!std::isfinite(value)) throw std::runtime_error("Nonfinite capped HEX moment.");
      const long double error = std::abs(value-reference[n][w]);
      worst[w] = std::max(worst[w],w == 0 ? error : error/(1+std::abs(reference[n][w])));
      if(w == 0 && n == 0) volumeError = error;
      if(w == 1 && error > 0) relativeTangent = std::max(relativeTangent,reference[n][w] == 0 ? std::numeric_limits<long double>::infinity() : error/std::abs(reference[n][w]));
    }
  }
  std::cout << std::setprecision(16) << element << ',' << psi.size() << ',' << blocks << ',' << work.axis << ',' << work.evaluations << ',' << work.projectedWork << ',' << work.fixedFibers << ',' << work.volumePoints << ',' << ms << ',' << FELevelSetMoments::QuadratureWarningCount()-warnings << ',' << volumeError << ',' << relativeTangent;
  for(unsigned w = 0; w < worst.size(); ++w) { std::cout << ','; if(w < blocks) std::cout << worst[w]; }
  std::cout << '\n';
  if(psi.size() == 27 && work.fixedFibers == 0 && (relativeTangent > 1e-8L || *std::max_element(worst.begin(),worst.end()) > 1e-8L)) throw std::runtime_error("An adaptive HEX27 result missed its reference tolerance.");
  if(work.usedFixedRule) for(unsigned w = 0; w < blocks; ++w) {
    const long double benchmark = fixedErrors[std::min(w,2U)];
    if(worst[w] > benchmark*(1+1e-6L)+5e-13L) throw std::runtime_error("Fixed HEX reference error increased for element "+std::to_string(element)+" weight "+std::to_string(w));
  }
  return work.fixedFibers != 0;
}

}

void TestHexElements(const std::string& path, unsigned nodes, const std::string& moments, bool benchmark, int budget) {
  const bool capped = budget >= 0;
  const std::array<const char*,5> names = {{"volume","tangential","nx","ny","nz"}};
  std::ifstream input(path), reduced(moments), fixedReference;
  if(capped) fixedReference.open(path.substr(0,path.find_last_of("/\\")+1)+"hex_fixed_degree5_errors.txt");
  if(!input || (nodes != 27 && !reduced)) throw std::runtime_error("Cannot open recorded HEX fixtures.");
  CutFemWeight_LS<double,boost::multiprecision::cpp_bin_float_quad> five(HEX,5,"legendre"), two(HEX,5,"legendre");
  const std::vector<std::vector<long double>> rows = Hex27MomentRows(five);
  if(benchmark) std::cout << "element,cut_nodes,basis_nodes,weights,ms,warnings\n";
  if(capped) std::cout << "element,nodes,weights,axis,work,forecast,fixed_fibers,volume_points,ms,warnings,phase_error,tangent_relative,volume_abs,tangent_scaled,nx_scaled,ny_scaled,nz_scaled\n";
  unsigned failed = 0, warningCases = 0, momentFailures = 0, relativeTangentialFailures = 0, differentWeights = 0;
  unsigned fixedCalls = 0;
  bool earlyDirectFallback = false;
  for(unsigned element : recordedElements) {
    std::vector<double> psi(27), volume, tangential, twoVolume, twoTangential;
    std::vector<std::vector<double>> coordinates(3,std::vector<double>(27)), normals;
    std::vector<std::array<long double,5>> expected(rows.size());
    ReadRecordedHex(input,element,psi,coordinates,expected);
    if(benchmark) {
      for(unsigned count : {8U,20U,27U}) {
        const std::vector<double> cut(psi.begin(),psi.begin()+count);
        for(bool combined : {false,true}) TimeHexCall(element,count,cut,coordinates,combined);
        if(count != 27) { const std::vector<double> elevated = EnrichHexCut(cut); for(bool combined : {false,true}) TimeHexCall(element,count,elevated,coordinates,combined); }
      }
      continue;
    }
    if(nodes != 27) { ReadHexHeader(reduced,nodes,element); ReadHexMoments(reduced,expected,element); }
    psi.resize(nodes);
    if(capped) {
      unsigned id;
      std::array<std::array<long double,3>,3> fixedErrors;
      if(!(fixedReference >> id) || id != element) throw std::runtime_error("Missing fixed HEX error reference for element "+std::to_string(element));
      for(std::array<long double,3>& errors : fixedErrors) for(long double& value : errors) if(!(fixedReference >> value) || !std::isfinite(value) || value < 0) throw std::runtime_error("Invalid fixed HEX error reference.");
      const unsigned family = nodes == 8 ? 0 : (nodes == 20 ? 1 : 2);
      fixedCalls += MeasureCappedHex(two,element,2,psi,coordinates,rows,expected,fixedErrors[family],budget);
      fixedCalls += MeasureCappedHex(five,element,5,psi,coordinates,rows,expected,fixedErrors[family],budget);
      if(budget == 0) continue;
      const bool previouslyRetried = (nodes == 8 && element == 69612) || (nodes == 20 && element == 69490) || (nodes == 27 && element == 69491);
      for(const FELevelSetMoments::HexFallbackWork* work : {&two.GetLastHexFallbackWork(),&five.GetLastHexFallbackWork()}) {
        const bool predictedFallback = work->usedFixedRule && work->evaluations < 50000 && work->projectedWork > 50000;
        if(previouslyRetried && !predictedFallback) throw std::runtime_error("Expected direct HEX fallback after the first-axis forecast for element "+std::to_string(element));
        if(predictedFallback) earlyDirectFallback = true;
      }
      continue;
    }
    const CutFemLevelSetData data(HEX,psi);
    const unsigned long long initialWarnings = FELevelSetMoments::QuadratureWarningCount(), retries = FELevelSetMoments::OuterIntervalQuadrature::Statistics(3).predictedBudgetRetries;
    five.GetTangentialAndNormalSurfaceWeightsFromLevelSetData(data,coordinates,volume,tangential,normals,1e-8,1e-8);
    const unsigned long long fiveWarnings = FELevelSetMoments::QuadratureWarningCount()-initialWarnings;
    if(nodes == 27 && element == 12972 && FELevelSetMoments::OuterIntervalQuadrature::Statistics(3).predictedBudgetRetries == retries) throw std::runtime_error("HEX27 element 12972 did not exercise a predicted budget retry.");
    two.GetTangentialSurfaceWeightsFromLevelSetData(data,coordinates,twoVolume,twoTangential,1e-8,1e-8);
    const unsigned long long twoWarnings = FELevelSetMoments::QuadratureWarningCount()-initialWarnings-fiveWarnings;
    const bool different = twoVolume != volume || twoTangential != tangential;
    if(normals.size() != 3) throw std::runtime_error("Missing normal weights for element "+std::to_string(element));
    const std::array<const std::vector<double>*,7> weights = {{&volume,&tangential,&normals[0],&normals[1],&normals[2],&twoVolume,&twoTangential}};
    for(const std::vector<double>* w : weights) if(w->size() != five.GetGaussQuadraturePointNumber()) throw std::runtime_error("Incomplete fitted weights for element "+std::to_string(element));
    long double worst = 0, relativeTangential = 0;
    unsigned worstRow = 0, worstWeight = 0;
    for(unsigned row = 0; row < rows.size(); ++row) for(unsigned w = 0; w < weights.size(); ++w) {
      const unsigned component = w%5;
      long double fitted = 0;
      for(unsigned gp = 0; gp < rows[row].size(); ++gp) fitted += rows[row][gp]*(*weights[w])[gp];
      const long double reference = expected[row][component];
      const long double scale = component == 0 ? 1 : 1+std::abs(reference);
      const long double error = std::abs(fitted-reference);
      const long double scaled = error == 0 ? 0 : error/scale;
      if(!std::isfinite(fitted) || !std::isfinite(scaled)) throw std::runtime_error("Nonfinite fitted moment for element "+std::to_string(element));
      if(component == 1 && error > 0) relativeTangential = std::max(relativeTangential,reference == 0 ? std::numeric_limits<long double>::infinity() : error/std::abs(reference));
      if(scaled > worst) { worst = scaled; worstRow = row; worstWeight = w; }
    }
    warningCases += fiveWarnings != 0 || twoWarnings != 0;
    momentFailures += worst > 1e-8L;
    relativeTangentialFailures += relativeTangential > 1e-8L;
    differentWeights += different;
    if(fiveWarnings || twoWarnings || different || worst > 1e-8L || relativeTangential > 1e-8L) {
      ++failed;
      std::cout << "HEX" << nodes << " element " << element << " warnings(two,five)=(" << twoWarnings << ',' << fiveWarnings << ") differing_shared_weights=" << different << " worst_scaled_moment=" << std::setprecision(9) << worst << " relative_tangential=" << relativeTangential << " row=" << worstRow << " weight=" << names[worstWeight%5] << '\n';
    }
  }
  std::string extra;
  if((input >> extra) || (nodes != 27 && (reduced >> extra)) || (capped && (fixedReference >> extra))) throw std::runtime_error("Unexpected data after the recorded HEX elements.");
  if(budget > 0) TestFixedHexPolicy(nodes);
  if(budget > 0 && (fixedCalls == 0 || fixedCalls == 2*recordedElements.size() || !earlyDirectFallback)) throw std::runtime_error("Bounded HEX replay must exercise adaptive success and an early direct fallback.");
  if(benchmark || capped) return;
  std::cout << "HEX" << nodes << " checked " << recordedElements.size() << " elements, " << recordedElements.size()*rows.size()*7 << " fitted moments, " << warningCases << " elements with warnings, " << momentFailures << " above mixed tolerance, " << relativeTangentialFailures << " above relative tangential tolerance, " << differentWeights << " with differing shared weights.\n";
  if(failed) throw std::runtime_error(std::to_string(failed)+" recorded HEX"+std::to_string(nodes)+" elements failed.");
}

void ReplaySpatialFallback(GeomElType shape, const std::string& path, bool benchmark) {
  std::ifstream input(path);
  if(!input) throw std::runtime_error("Cannot open the spatial replay fixture.");
  const std::vector<std::array<long double,3>>& points = CutFemLevelSetData::GetUnitReferenceNodes(shape);
  std::vector<double> psi(27),nodal(points.size());
  std::vector<std::vector<double>> hexCoordinates(3,std::vector<double>(27)), coordinates(3,std::vector<double>(points.size()));
  std::vector<std::array<long double,5>> hexMoments(56);
  CutFemWeight_LS<double,boost::multiprecision::cpp_bin_float_quad> rule(shape,5,"legendre");
  rule.SetSpatialFallback(true,50000);
  unsigned fixed = 0, predicted = 0;
  if(benchmark) std::cout << "element,nodes,axis,work,forecast,fixed_fibers,volume_points,ms\n";
  for(unsigned element : recordedElements) {
    ReadRecordedHex(input,element,psi,hexCoordinates,hexMoments);
    for(unsigned component = 0; component < 4; ++component) {
      const CutFemLevelSetData source(HEX,component == 0 ? psi : hexCoordinates[component-1]);
      std::vector<double>& target = component == 0 ? nodal : coordinates[component-1];
      for(unsigned n = 0; n < points.size(); ++n) target[n] = source.Evaluate({points[n][0],points[n][1],points[n][2]});
    }
    for(FEOrder family : {FIRST,SERENDIPITY,SECOND}) {
      const unsigned count = CutFemLevelSetData::NodalCount(shape,family);
      const std::vector<double> cut(nodal.begin(),nodal.begin()+count);
      std::vector<double> volume,tangent;
      std::vector<std::vector<double>> normals;
      const unsigned long long warnings = FELevelSetMoments::QuadratureWarningCount();
      const std::chrono::steady_clock::time_point start = std::chrono::steady_clock::now();
      rule.GetTangentialAndNormalSurfaceWeightsFromNodalGeometry(cut,coordinates,volume,tangent,normals,1e-8,1e-8);
      const double ms = std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-start).count();
      const FELevelSetMoments::SpatialFallbackWork& work = rule.GetLastSpatialFallbackWork();
      if(work.evaluations > 50000 || work.fixedFibers != (work.usedFixedRule ? 49152U : 0U) || work.volumePoints%64 || normals.size() != 3 || warnings != FELevelSetMoments::QuadratureWarningCount()) throw std::runtime_error("Incomplete bounded spatial replay at element "+std::to_string(element));
      for(const std::vector<double>* weights : {&volume,&tangent,&normals[0],&normals[1],&normals[2]}) {
        if(weights->size() != rule.GetGaussQuadraturePointNumber()) throw std::runtime_error("Incomplete fitted spatial weights.");
        for(double weight : *weights) if(!std::isfinite(weight)) throw std::runtime_error("Nonfinite spatial replay weight.");
      }
      fixed += work.usedFixedRule;
      predicted += work.usedFixedRule && work.evaluations < 50000 && work.projectedWork > 50000;
      if(benchmark) std::cout << element << ',' << count << ',' << work.axis << ',' << work.evaluations << ',' << work.projectedWork << ',' << work.fixedFibers << ',' << work.volumePoints << ',' << ms << '\n';
    }
  }
  if(fixed == 0 || fixed == 3*recordedElements.size() || predicted == 0) throw std::runtime_error("Spatial replay did not exercise adaptive success and forecast-based fallback.");
}
