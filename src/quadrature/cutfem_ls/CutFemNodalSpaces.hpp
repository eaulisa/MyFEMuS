#ifndef FEMUS_CUT_FEM_NODAL_SPACES_HPP
#define FEMUS_CUT_FEM_NODAL_SPACES_HPP

inline CutFemLevelSetData::LowerSpace CutFemLevelSetData::BuildLowerSpace(GeomElType geometry, FEOrder family) {
  LowerSpace space;
  const unsigned dimension = Dimension(geometry), count = NodalCount(geometry,family), size = PolynomialSize(dimension,2), degree = family == FIRST ? 1U : 2U;
  const std::vector<std::array<long double,3>>& points = ReferenceNodes(geometry);
  std::vector<unsigned> powers;
  std::array<bool,27> active = {};
  for(unsigned n = 0; n < size; ++n) {
    const std::array<unsigned,3> p = PowerExponents(n,dimension,2);
    if(*std::max_element(p.begin(),p.end()) > degree) continue;
    if((geometry == TRI || geometry == TET) && p[0]+p[1]+p[2] > degree) continue;
    if(geometry == WEDGE && (p[0]+p[1] > degree || (p[2] == 2 && p[0]+p[1] > 1))) continue;
    if((geometry == HEX || geometry == QUAD) && std::count(p.begin(),p.end(),2U) > 1) continue;
    if(dimension == 2) space.rowDegree[p[0]] = p[1];
    if(dimension == 3) { space.rowDegree[p[0]] = p[1]; space.lineDegree[3*p[0]+p[1]] = p[2]; }
    powers.push_back(n);
    active[n] = true;
  }
  if(powers.size() != count) throw std::logic_error("Incorrect FEMuS polynomial space.");
  std::array<std::array<long double,54>,27> matrix = {};
  for(unsigned node = 0; node < count; ++node) {
    for(unsigned column = 0; column < count; ++column) {
      const std::array<unsigned,3> p = PowerExponents(powers[column],dimension,2);
      long double value = 1;
      for(unsigned axis = 0; axis < dimension; ++axis) value *= Power(points[node][axis],p[axis]);
      matrix[node][column] = value;
    }
    matrix[node][count+node] = 1;
  }
  for(unsigned column = 0; column < count; ++column) {
    unsigned pivot = column;
    for(unsigned row = column+1; row < count; ++row) if(std::abs(matrix[row][column]) > std::abs(matrix[pivot][column])) pivot = row;
    if(matrix[pivot][column] == 0) throw std::logic_error("Singular FEMuS interpolation table.");
    std::swap(matrix[pivot],matrix[column]);
    const long double diagonal = matrix[column][column];
    for(unsigned entry = column; entry < 2*count; ++entry) matrix[column][entry] /= diagonal;
    for(unsigned row = 0; row < count; ++row) if(row != column && matrix[row][column] != 0) {
      const long double factor = matrix[row][column];
      for(unsigned entry = column; entry < 2*count; ++entry) matrix[row][entry] -= factor*matrix[column][entry];
    }
  }
  for(unsigned column = 0; column < count; ++column) for(unsigned node = 0; node < count; ++node) {
    const long double weight = matrix[column][count+node];
    if(weight == 0) continue;
    space.basis[node][powers[column]] = weight;
    space.terms.push_back({powers[column],node});
  }
  std::array<unsigned,3> orders = {};
  for(unsigned axis = 0; axis < dimension; ++axis) orders[axis] = degree;
  std::vector<long double> monomial(size,0), controls;
  for(unsigned power : powers) {
    monomial[power] = 1;
    ConvertToBernstein(monomial,geometry,orders,controls);
    for(unsigned n = 0; n < controls.size(); ++n) if(controls[n] != 0) space.bernstein.push_back({n,power,controls[n]});
    monomial[power] = 0;
  }
  if(family == FIRST) {
    const std::vector<std::array<unsigned,3>>& indices = CachedBernsteinIndices(geometry,orders);
    for(const std::array<unsigned,3>& index : indices) {
      unsigned n = 0;
      while(n < count && (points[n][0] != index[0] || points[n][1] != index[1] || points[n][2] != index[2])) ++n;
      if(n == count) throw std::logic_error("Missing FEMuS vertex for a linear Bernstein control.");
      space.vertices.push_back(n);
    }
  }
  for(unsigned axis = 0; axis < dimension; ++axis) {
    unsigned stride = 1;
    for(unsigned next = axis+1; next < dimension; ++next) stride *= 3;
    for(unsigned row = 0; row < size/3; ++row) {
      const unsigned base = row/stride*3*stride+row%stride;
      if(active[base]) space.fibers[axis].push_back({row,base,stride,active[base+2*stride] ? 2U : (active[base+stride] ? 1U : 0U)});
    }
  }
  return space;
}

inline const CutFemLevelSetData::LowerSpace& CutFemLevelSetData::GetLowerSpace(GeomElType geometry, FEOrder family) {
  static const std::array<LowerSpace,11> spaces = {{BuildLowerSpace(HEX,FIRST),BuildLowerSpace(HEX,SERENDIPITY),BuildLowerSpace(TET,FIRST),BuildLowerSpace(TET,SERENDIPITY),BuildLowerSpace(WEDGE,FIRST),BuildLowerSpace(WEDGE,SERENDIPITY),BuildLowerSpace(QUAD,FIRST),BuildLowerSpace(QUAD,SERENDIPITY),BuildLowerSpace(TRI,FIRST),BuildLowerSpace(TRI,SERENDIPITY),BuildLowerSpace(LINE,FIRST)}};
  return spaces[2*geometry+(family == SERENDIPITY ? 1 : 0)];
}

inline const std::array<std::array<long double,27>,27>& CutFemLevelSetData::NodalBasis(GeomElType geometry, unsigned count) {
  if(count != NodeCount(geometry)) return GetLowerSpace(geometry,NodalFamily(geometry,count)).basis;
  static const std::array<std::array<std::array<long double,27>,27>,6> tables = BuildInterpolationTables();
  return tables[geometry];
}

template<class Real> inline void CutFemLevelSetData::ExpandLower(GeomElType geometry, FEOrder family, const std::vector<Real>& nodal, std::vector<long double>& power) {
  const LowerSpace& space = GetLowerSpace(geometry,family);
  power.assign(PolynomialSize(Dimension(geometry),2),0);
  std::array<long double,27> correction = {};
  for(const std::array<unsigned,2>& term : space.terms) Accumulate(space.basis[term[1]][term[0]]*nodal[term[1]],power[term[0]],correction[term[0]]);
}

inline long double CutFemLevelSetData::EvaluateNative(const long double* p, const long double* point) const {
  if(_family == SECOND) return EvaluateUnchecked(p,_dimension,2,point);
  const unsigned degree = _family == FIRST ? 1 : 2;
  if(_dimension == 1) return p[0]+point[0]*p[1];
  const LowerSpace& space = GetLowerSpace(_geometry,_family);
  long double value = 0;
  for(int i = degree; i >= 0; --i) {
    long double row = 0;
    for(int j = space.rowDegree[i]; j >= 0; --j) {
      const unsigned ij = 3*i+j;
      long double entry;
      if(_dimension == 2) entry = p[ij];
      else {
        const long double* line = p+3*ij;
        const unsigned height = space.lineDegree[ij];
        entry = height == 2 ? EvaluateQuadratic(line,1,point[2]) : (height == 1 ? line[0]+point[2]*line[1] : line[0]);
      }
      row = entry+point[1]*row;
    }
    value = row+point[0]*value;
  }
  return value;
}

inline void CutFemLevelSetData::RestrictLower(const std::vector<long double>& input, unsigned axis, long double coordinate, const std::array<long double,3>& scales, std::vector<long double>& output) const {
  output.assign(input.size()/3,0);
  const std::vector<std::array<unsigned,4>>& rows = GetLowerSpace(_geometry,_family).fibers[axis];
  for(const std::array<unsigned,4>& row : rows) {
    const long double* p = input.data()+row[1];
    output[row[0]] = row[3] == 2 ? EvaluateQuadratic(p,row[2],coordinate) : (row[3] == 1 ? p[0]+coordinate*p[row[2]] : p[0]);
  }
  const std::array<long double,3> origin = {};
  for(unsigned next = 0; next+1 < _dimension; ++next) if(scales[next] != 1) AffinePower(output,_dimension-1,2,next,origin[next],scales[next],output);
}

#endif
