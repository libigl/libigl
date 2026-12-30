// This file is part of libigl, a simple c++ geometry processing library.
//
// Copyright (C) 2013 Alec Jacobson <alecjacobson@gmail.com>
//
// This Source Code Form is subject to the terms of the Mozilla Public License
// v. 2.0. If a copy of the MPL was not distributed with this file, You can
// obtain one at http://mozilla.org/MPL/2.0/.
#include "readOFF.h"
#include "list_to_matrix.h"

template <typename Scalar, typename Index>
IGL_INLINE bool igl::readOFF(
  const std::string off_file_name,
  std::vector<std::vector<Scalar > > & V,
  std::vector<std::vector<Index > > & F,
  std::vector<std::vector<Scalar > > & N,
  std::vector<std::vector<Scalar > > & C)
{
  FILE * off_file = fopen(off_file_name.c_str(),"r");
  if(NULL==off_file)
  {
    printf("IOError: %s could not be opened...\n",off_file_name.c_str());
    return false;
  }
  return readOFF(off_file,V,F,N,C);
}

template <typename Scalar, typename Index>
IGL_INLINE bool igl::readOFF(
  FILE * off_file,
  std::vector<std::vector<Scalar > > & V,
  std::vector<std::vector<Index > > & F,
  std::vector<std::vector<Scalar > > & N,
  std::vector<std::vector<Scalar > > & C)
{
  V.clear();
  F.clear();
  N.clear();
  C.clear();

  // Measure the file size before reading anything: on Windows, ftell() is
  // not reliable on a buffered text-mode stream with LF line endings, so
  // seeking back to a position taken after the counts line can land in the
  // middle of the vertex list.  The bound below then also covers the
  // header and counts lines, which only loosens it by a few dozen bytes.
  long long remaining_bytes = -1;
  {
    const long start = ftell(off_file);
    if(start>=0 && fseek(off_file,0,SEEK_END)==0)
    {
      const long end = ftell(off_file);
      if(fseek(off_file,start,SEEK_SET)!=0)
      {
        fclose(off_file);
        return false;
      }
      if(end>=start)
      {
        remaining_bytes = (long long)(end-start);
      }
    }
  }

  // First line is always OFF
  char header[1000];
  const std::string OFF("OFF");
  const std::string NOFF("NOFF");
  const std::string COFF("COFF");
  if(fscanf(off_file,"%999s\n",header)!=1
     || !(
       std::string(header).compare(0, OFF.length(), OFF)==0 ||
       std::string(header).compare(0, COFF.length(), COFF)==0 ||
       std::string(header).compare(0,NOFF.length(),NOFF)==0))
  {
    printf("Error: readOFF() first line should be OFF or NOFF or COFF, not %s...",header);
    fclose(off_file);
    return false;
  }
  bool has_normals = std::string(header).compare(0,NOFF.length(),NOFF)==0;
  bool has_vertexColors = std::string(header).compare(0,COFF.length(),COFF)==0;
  // Second line is #vertices #faces #edges
  int number_of_vertices;
  int number_of_faces;
  int number_of_edges;
  char tic_tac_toe[2];
  char line[1000];
  bool still_comments = true;
  while(still_comments)
  {
    if(fgets(line,1000,off_file)==NULL)
    {
      printf("Error: readOFF() missing vertex/face counts\n");
      fclose(off_file);
      return false;
    }
    still_comments = (line[0] == '#' || line[0] == '\n');
  }
  if(sscanf(line,"%d %d %d",&number_of_vertices,&number_of_faces,
        &number_of_edges)!=3
     || number_of_vertices<0 || number_of_faces<0 || number_of_edges<0)
  {
    printf("Error: readOFF() invalid vertex/face counts\n");
    fclose(off_file);
    return false;
  }
  // The claimed counts size the output lists below, so bound them by what
  // the rest of the file could possibly contain before allocating: a vertex
  // needs at least "0 0 0" plus a separator and a face at least its valence
  // digit plus a separator (the final record may omit the separator).
  // Without this, a few dozen bytes can claim tens of millions of vertices
  // or faces and force gigabytes of value-initialised lists.  Streams that
  // cannot be seeked keep the previous behaviour.
  if(remaining_bytes>=0
     && 6LL*number_of_vertices + 2LL*number_of_faces > remaining_bytes+2)
  {
    printf("Error: readOFF() claimed counts exceed file size\n");
    fclose(off_file);
    return false;
  }
  V.resize(number_of_vertices);
  if (has_normals)
    N.resize(number_of_vertices);
  if (has_vertexColors)
    C.resize(number_of_vertices);
  F.resize(number_of_faces);
  //printf("%s %d %d %d\n",(has_normals ? "NOFF" : "OFF"),number_of_vertices,number_of_faces,number_of_edges);
  // Read vertices
  for(int i = 0;i<number_of_vertices;)
  {
    if(fgets(line, 1000, off_file)==NULL)
    {
      // Do not reparse the previous line: a truncated file would otherwise
      // fabricate the remaining vertices and report success.
      printf("Error: readOFF() truncated vertex list\n");
      fclose(off_file);
      return false;
    }
    double x,y,z,nx,ny,nz;
    if(sscanf(line, "%lg %lg %lg %lg %lg %lg",&x,&y,&z,&nx,&ny,&nz)>= 3)
    {
      std::vector<Scalar > vertex;
      vertex.resize(3);
      vertex[0] = x;
      vertex[1] = y;
      vertex[2] = z;
      V[i] = vertex;

      if (has_normals)
      {
        std::vector<Scalar > normal;
        normal.resize(3);
        normal[0] = nx;
        normal[1] = ny;
        normal[2] = nz;
        N[i] = normal;
      }

      if (has_vertexColors)
      {
        C[i].resize(3);
        C[i][0] = nx / 255.0;
        C[i][1] = ny / 255.0;
        C[i][2] = nz / 255.0;
      }
      i++;
    }else if(
        fscanf(off_file,"%1[#]",tic_tac_toe)==1)
    {
      fscanf(off_file,"%*[^\n]");
    }else
    {
      printf("Error: bad line (%d)\n",i);
      if(feof(off_file))
      {
        fclose(off_file);
        return false;
      }
    }
  }
  // Read faces
  for(int i = 0;i<number_of_faces;)
  {
    std::vector<Index > face;
    int valence;
    if(fscanf(off_file,"%d",&valence)==1)
    {
      // Each claimed index needs at least a digit and a separator in the
      // file, so the same remaining-bytes bound applies to the valence.
      if(valence<0
         || (remaining_bytes>=0 && 2LL*valence > remaining_bytes+2))
      {
        printf("Error: readOFF() invalid face valence\n");
        fclose(off_file);
        return false;
      }
      face.resize(valence);
      for(int j = 0;j<valence;j++)
      {
        int index;
        if((j<valence-1
              ? fscanf(off_file,"%d",&index)
              : fscanf(off_file,"%d%*[^\n]",&index))!=1)
        {
          printf("Error: readOFF() truncated face list\n");
          fclose(off_file);
          return false;
        }

        face[j] = index;
      }
      F[i] = face;
      i++;
    }else if(
             fscanf(off_file,"%1[#]",tic_tac_toe)==1)
    {
      fscanf(off_file,"%*[^\n]");
    }else
    {
      printf("Error: bad line\n");
      fclose(off_file);
      return false;
    }
  }
  fclose(off_file);
  return true;
}


#ifndef IGL_NO_EIGEN
template <typename DerivedV, typename DerivedF>
IGL_INLINE bool igl::readOFF(
  const std::string str,
  Eigen::PlainObjectBase<DerivedV>& V,
  Eigen::PlainObjectBase<DerivedF>& F)
{
  std::vector<std::vector<double> > vV;
  std::vector<std::vector<double> > vN;
  std::vector<std::vector<int> > vF;
  std::vector<std::vector<double> > vC;
  bool success = igl::readOFF(str,vV,vF,vN,vC);
  if(!success)
  {
    // readOFF(str,vV,vF,vN,vC) should have already printed an error
    // message to stderr
    return false;
  }
  bool V_rect = igl::list_to_matrix(vV,V);
  if(!V_rect)
  {
    // igl::list_to_matrix(vV,V) already printed error message to std err
    return false;
  }
  bool F_rect = igl::list_to_matrix(vF,F);
  if(!F_rect)
  {
    // igl::list_to_matrix(vF,F) already printed error message to std err
    return false;
  }
  return true;
}


template <typename DerivedV, typename DerivedF>
IGL_INLINE bool igl::readOFF(
  const std::string str,
  Eigen::PlainObjectBase<DerivedV>& V,
  Eigen::PlainObjectBase<DerivedF>& F,
  Eigen::PlainObjectBase<DerivedV>& N)
{
  std::vector<std::vector<double> > vV;
  std::vector<std::vector<double> > vN;
  std::vector<std::vector<int> > vF;
  std::vector<std::vector<double> > vC;
  bool success = igl::readOFF(str,vV,vF,vN,vC);
  if(!success)
  {
    // readOFF(str,vV,vF,vC) should have already printed an error
    // message to stderr
    return false;
  }
  bool V_rect = igl::list_to_matrix(vV,V);
  if(!V_rect)
  {
    // igl::list_to_matrix(vV,V) already printed error message to std err
    return false;
  }
  bool F_rect = igl::list_to_matrix(vF,F);
  if(!F_rect)
  {
    // igl::list_to_matrix(vF,F) already printed error message to std err
    return false;
  }

  if (vN.size())
  {
    bool N_rect = igl::list_to_matrix(vN,N);
    if(!N_rect)
    {
      // igl::list_to_matrix(vN,N) already printed error message to std err
      return false;
    }
  }

  //Warning: RGB colors will be returned in the N matrix
  if (vC.size())
  {
    bool C_rect = igl::list_to_matrix(vC,N);
    if(!C_rect)
    {
      // igl::list_to_matrix(vC,N) already printed error message to std err
      return false;
    }
  }

  return true;
}
#endif


#ifdef IGL_STATIC_LIBRARY
// Explicit template instantiation
// generated by autoexplicit.sh
template bool igl::readOFF<double, int>(std::basic_string<char, std::char_traits<char>, std::allocator<char> >, std::vector<std::vector<double, std::allocator<double> >, std::allocator<std::vector<double, std::allocator<double> > > >&, std::vector<std::vector<int, std::allocator<int> >, std::allocator<std::vector<int, std::allocator<int> > > >&, std::vector<std::vector<double, std::allocator<double> >, std::allocator<std::vector<double, std::allocator<double> > > >&, std::vector<std::vector<double, std::allocator<double> >, std::allocator<std::vector<double, std::allocator<double> > > >&);
// generated by autoexplicit.sh
template bool igl::readOFF<Eigen::Matrix<double, -1, 3, 0, -1, 3>, Eigen::Matrix<int, -1, -1, 0, -1, -1> >(std::basic_string<char, std::char_traits<char>, std::allocator<char> >, Eigen::PlainObjectBase<Eigen::Matrix<double, -1, 3, 0, -1, 3> >&, Eigen::PlainObjectBase<Eigen::Matrix<int, -1, -1, 0, -1, -1> >&);
// generated by autoexplicit.sh
template bool igl::readOFF<Eigen::Matrix<double, -1, -1, 0, -1, -1>, Eigen::Matrix<int, -1, -1, 0, -1, -1> >(std::basic_string<char, std::char_traits<char>, std::allocator<char> >, Eigen::PlainObjectBase<Eigen::Matrix<double, -1, -1, 0, -1, -1> >&, Eigen::PlainObjectBase<Eigen::Matrix<int, -1, -1, 0, -1, -1> >&);
template bool igl::readOFF<Eigen::Matrix<double, -1, 3, 1, -1, 3>, Eigen::Matrix<unsigned int, -1, -1, 1, -1, -1> >(std::basic_string<char, std::char_traits<char>, std::allocator<char> >, Eigen::PlainObjectBase<Eigen::Matrix<double, -1, 3, 1, -1, 3> >&, Eigen::PlainObjectBase<Eigen::Matrix<unsigned int, -1, -1, 1, -1, -1> >&);
template bool igl::readOFF<Eigen::Matrix<double, -1, 3, 0, -1, 3>, Eigen::Matrix<int, -1, 3, 0, -1, 3> >(std::string, Eigen::PlainObjectBase<Eigen::Matrix<double, -1, 3, 0, -1, 3> >&, Eigen::PlainObjectBase<Eigen::Matrix<int, -1, 3, 0, -1, 3> >&);
template bool igl::readOFF<Eigen::Matrix<double, -1, -1, 0, -1, -1>, Eigen::Matrix<int, -1, -1, 0, -1, -1> >(std::basic_string<char, std::char_traits<char>, std::allocator<char> >, Eigen::PlainObjectBase<Eigen::Matrix<double, -1, -1, 0, -1, -1> >&, Eigen::PlainObjectBase<Eigen::Matrix<int, -1, -1, 0, -1, -1> >&, Eigen::PlainObjectBase<Eigen::Matrix<double, -1, -1, 0, -1, -1> >&);
#endif
