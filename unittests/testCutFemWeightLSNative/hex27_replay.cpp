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

std::vector<double> EnrichHexCut(const std::vector<double>& nodal);

namespace {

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

}

void TestHexElements(const std::string& path, unsigned nodes, const std::string& moments, bool benchmark) {
  const std::array<unsigned,47> elements = {{7325,7691,23611,62600,62639,62641,62648,62749,62928,62932,63591,63641,63797,63950,63955,63957,64113,64118,67379,67540,67750,67908,68935,69421,69428,69490,69491,69612,12972,74158,0,27972,1742,70762,6355,40139,43686,5091,17138,66965,1743,6356,17139,40140,1744,12984,27976}};
  const std::array<const char*,5> names = {{"volume","tangential","nx","ny","nz"}};
  std::ifstream input(path), reduced(moments);
  if(!input || (nodes != 27 && !reduced)) throw std::runtime_error("Cannot open recorded HEX fixtures.");
  CutFemWeight_LS<double,boost::multiprecision::cpp_bin_float_quad> five(HEX,5,"legendre"), two(HEX,5,"legendre");
  const std::vector<std::vector<long double>> rows = Hex27MomentRows(five);
  if(benchmark) std::cout << "element,cut_nodes,basis_nodes,weights,ms,warnings\n";
  unsigned failed = 0, warningCases = 0, momentFailures = 0, relativeTangentialFailures = 0, differentWeights = 0;
  for(unsigned element : elements) {
    ReadHexHeader(input,27,element);
    std::vector<double> psi(27), volume, tangential, twoVolume, twoTangential;
    std::vector<std::vector<double>> coordinates(3,std::vector<double>(27)), normals;
    for(unsigned n = 0; n < 27; ++n) if(!(input >> psi[n] >> coordinates[0][n] >> coordinates[1][n] >> coordinates[2][n])) throw std::runtime_error("Invalid nodes for element "+std::to_string(element));
    std::string label;
    if(!(input >> label) || label != "MOMENTS") throw std::runtime_error("Missing moment references for element "+std::to_string(element));
    std::vector<std::array<long double,5>> expected(rows.size());
    ReadHexMoments(input,expected,element);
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
  if((input >> extra) || (nodes != 27 && (reduced >> extra))) throw std::runtime_error("Unexpected data after the recorded HEX elements.");
  if(benchmark) return;
  std::cout << "HEX" << nodes << " checked " << elements.size() << " elements, " << elements.size()*rows.size()*7 << " fitted moments, " << warningCases << " elements with warnings, " << momentFailures << " above mixed tolerance, " << relativeTangentialFailures << " above relative tangential tolerance, " << differentWeights << " with differing shared weights.\n";
  if(failed) throw std::runtime_error(std::to_string(failed)+" recorded HEX"+std::to_string(nodes)+" elements failed.");
}
