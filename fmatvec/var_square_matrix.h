/* Copyright (C) 2003-2005  Martin Förg

 * This library is free software; you can redistribute it and/or
 * modify it under the terms of the GNU Lesser General Public
 * License as published by the Free Software Foundation; either
 * version 2.1 of the License, or (at your option) any later version.
 * 
 * This library is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
 * Lesser General Public License for more details.
 * 
 * You should have received a copy of the GNU Lesser General Public
 * License along with this library; if not, write to the Free Software
 * Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston, MA  02110-1301  USA
 *
 * Contact:
 *   martin.o.foerg@googlemail.com
 *
 */

#ifndef var_square_matrix_h
#define var_square_matrix_h

#include "fixed_general_matrix.h"
#include <initializer_list>

namespace fmatvec {

  /*! 
   *  \brief This is a matrix class of general quadratic
   *  matrices.
   *
   * Template class SquareMatrix with shape type General and
   * atomic type AT. The storage form is dense. The template
   * parameter AT defines the atomic type of the vector. Valid
   * types are int, float, double, complex<float> and
   * complex<double> */
  template <class AT> class SquareMatrix<Var,AT> : public Matrix<General,Var,Var,AT> {

    using Matrix<General,Var,Var,AT>::M;

    public:
      static constexpr bool isVector {false};

      using value_type = AT;
      using shape_type = Square;

      /*! \brief Standard constructor
       *
       * Constructs a squarematrix with no size. 
       * */
      explicit SquareMatrix() : Matrix<General,Var,Var,AT>() { }

//      template<class Ini=All<AT>>
//      SquareMatrix(int m, Ini ini=All<AT>()) : Matrix<General,Var,Var,AT>(m,m,ini) { } 

      explicit SquareMatrix(int m, Noinit ini) : Matrix<General,Var,Var,AT>(m,m,ini) { } 
      explicit SquareMatrix(int m, Init ini=INIT, const AT &a=AT()) : Matrix<General,Var,Var,AT>(m,m,ini,a) { } 
      explicit SquareMatrix(int m, Eye ini, const AT &a=1) : Matrix<General,Var,Var,AT>(m,m,ini,a) { } 

      // move
      SquareMatrix(SquareMatrix<Var,AT> &&src)  noexcept : Matrix<General,Var,Var,AT>(std::move(src)) {}
      SquareMatrix<Var,AT>& operator=(SquareMatrix<Var,AT> &&src)  noexcept {
        M=src.M;
        src.M=0;
        this->N=src.N;
        src.N=0;
        delete[]this->ele;
        this->ele=src.ele;
        src.ele=nullptr;
        return *this;
      }

      /*! \brief Copy Constructor
       *
       * See SquareMatrix(const SquareMatrix<AT>&) 
       * */
      SquareMatrix(const SquareMatrix<Var,AT> &A) : Matrix<General,Var,Var,AT>(A) {
      }

      /*! \brief Copy Constructor
       *
       * See SquareMatrix(const SquareMatrix<AT>&) 
       * */
      template<class Row>
      SquareMatrix(const SquareMatrix<Row,AT> &A) : Matrix<General,Var,Var,AT>(A) {
      }

      /*! \brief Copy Constructor
       *
       * See SquareMatrix(const SquareMatrix<AT>&) 
       * */
      template<class Type, class Row, class Col>
      explicit SquareMatrix(const Matrix<Type,Row,Col,AT>&  A) : Matrix<General,Var,Var,AT>(A) {
	FMATVEC_ASSERT(A.rows() == A.cols(), AT); 
      }

      SquareMatrix(std::string_view str) : Matrix<General,Var,Var,AT>(str) { }
      // the const char* variant is explicitly deleted to avoid Matrix("[2,4;4,1]") which is slow.
      // if really needed use Matrix("[2,4;4,1]"sv).
      // but best (fastest) would be Matrix{{2,4},{4,1}}
      SquareMatrix(const char *str) = delete;

      SquareMatrix<Var,AT>& resize(int m, Noinit) {
        Matrix<General,Var,Var,AT>::resize(m,m,Noinit());
        return *this;
      }

      SquareMatrix<Var,AT>& resize(int m, Init ini=INIT, const AT &a=AT()) {
        Matrix<General,Var,Var,AT>::resize(m,m,ini,a);
        return *this;
      }

      SquareMatrix<Var,AT>& resize(int m, Eye ini, const AT &a=1) {
        Matrix<General,Var,Var,AT>::resize(m,m,ini,a);
        return *this;
      }

      //! Resize a var square matrix.
      //! Throw if the dimensions does not match or resize to this dimension.
      void resize(int m, int n) {
        if(n!=m)
          throw std::runtime_error("Cannot resize a square matrix with different dimensions for rows and columns.");
        resize(m);
      }

      /*! \brief Assignment operator
       *
       * Copies the matrix given by \em A.
       * \param A The matrix to be assigned.
       * \return A reference to the calling matrix.
       * */
      SquareMatrix<Var,AT>& operator=(const SquareMatrix<Var,AT> &A) {
	Matrix<General,Var,Var,AT>::operator=(A);
	return *this;
      }

      /*! \brief Assignment operator
       *
       * Copies the matrix given by \em A.
       * \param A The matrix to be assigned.
       * \return A reference to the calling matrix.
       * */
      template <class Type, class Row, class Col> SquareMatrix<Var,AT>& operator=(const Matrix<Type,Row,Col,AT> &A) {
	Matrix<General,Var,Var,AT>::operator=(A);
	return *this;
      }

      /*! \brief Matrix assignment
       *
       * Copies the matrix given by \em A.
       * \param A The matrix to be copied.
       * \return A reference to the calling matrix.
       * */
      template<class Type, class Row, class Col> SquareMatrix<Var,AT>& operator<<=(const Matrix<Type,Row,Col,AT> &A) {
        FMATVEC_ASSERT(A.rows() == A.cols(), AT);
	Matrix<General,Var,Var,AT>::operator<<=(A);
	return *this;
      }
      // move
      SquareMatrix<Var,AT>& operator<<=(SquareMatrix<Var,AT> &&src) {
        FMATVEC_ASSERT(src.rows() == src.cols(), AT);
	Matrix<General,Var,Var,AT>::operator<<=(std::move(src));
	return *this;
      }

      /*! \brief Size.
       *
       * \return The number of rows and columns of the matrix.
       * */
      int size() const {return M;}
      int rows() const {return M;}
      int cols() const {return M;}

      using Matrix<General,Var,Var,AT>::operator();
      using Matrix<General,Var,Var,AT>::e;

      /*! \brief Cast to std::vector<std::vector<AT>>.
       *
       * \return The std::vector<std::vector<AT>> representation of the matrix
       * */
      explicit inline operator std::vector<std::vector<AT>>() const;

      /*! \brief std::vector<std::vector<AT>> Constructor.
       * Constructs and initializes a matrix with a std::vector<std::vector<AT>> object.
       * An FMATVEC_ASSERT checks for constant length of each ro, UseExceptions<AT>::EXw.
       * \param m The std::vector<std::vector<AT>> the matrix will be initialized with.
       * */
      explicit SquareMatrix(const std::vector<std::vector<AT>> &m);

#ifndef SWIG
      /*! \brief Initializer list Constructor.
       *
       * Constructs and initializes a matrix with an initializer_list<std::initializer_list<AT>> object.
       * \param il The initializer list the matrix will be initialized with.
       * */
      SquareMatrix(std::initializer_list<std::initializer_list<AT>> il) : Matrix<General,Var,Var,AT>(il) { }
#endif

      inline const SquareMatrix<Var,AT> T() const;
  };

  template <class AT>
    inline const SquareMatrix<Var,AT> SquareMatrix<Var,AT>::T() const {
      SquareMatrix<Var,AT> A(size(),NONINIT);
      for(int i=0; i<M; i++)
        for(int j=0; j<M; j++)
          A.e(i,j) = e(j,i);
      return A;
    }

  template <class AT>
    inline SquareMatrix<Var,AT>::operator std::vector<std::vector<AT>>() const {
      std::vector<std::vector<AT>> ret(rows(),std::vector<AT>(cols()));
      for(int r=0; r<size(); r++) {
        for(int c=0; c<size(); c++)
          ret[r][c]= e(r,c);
      }
      return ret;
    }

  template <class AT>
    inline SquareMatrix<Var,AT>::SquareMatrix(const std::vector<std::vector<AT>> &m) : Matrix<General,Var,Var,AT>(static_cast<int>(m.size()),static_cast<int>(m.empty()?0:m[0].size()),NONINIT) {
      for(int r=0; r<rows(); r++) {
        if(static_cast<int>(m[r].size())!=cols())
          throw std::runtime_error("The rows of the input have different length.");
        for(int c=0; c<cols(); c++)
          e(r,c)=m[r][c];
      }
    }

}

#endif
