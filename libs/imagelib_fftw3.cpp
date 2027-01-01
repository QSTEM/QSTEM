#include <stdio.h>	/*  ANSI-C libraries */
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#include <fstream>

#include <stdexcept>

//#include "boost/shared_ptr.hpp"

#include "stemtypes_fftw3.h"
#include "imagelib_fftw3.h"
#include "memory_fftw3.h"	/* memory allocation routines */
#include "nexus_io.h"

#define _CRTDBG_MAP_ALLOC
#include <stdio.h>	/* ANSI C libraries */
#include <stdlib.h>
#ifdef _WIN32
#if _DEBUG
#include <crtdbg.h>
#endif
#endif

#define VERSION 1  // please update this number, if anything in the image header 
                   // format changes.

CImageIO::CImageIO(int nx, int ny) :
  m_headerSize(56),
  m_params(std::vector<double>()),
  m_paramSize(0),
  m_nx(nx),
  m_ny(ny),
  m_version(VERSION),
  m_t(0.0),
  m_dx(1.0),
  m_dy(1.0),
  m_comment("")
{
};

CImageIO::CImageIO(int nx, int ny, double t, double dx, double dy,
			  std::vector<double> params, std::string comment) :
m_headerSize(56),
m_params(params),
m_nx(nx),
m_ny(ny),
m_version(VERSION),
m_t(t),
m_dx(dx),
m_dy(dy),
m_comment("")
{
};

void CImageIO::WriteComplexImage(void **pix, const char *fileName) {
  m_dataSize = 2*sizeof(float_tt);
  m_complexFlag = 1;
  
  WriteData(pix, fileName);
}

void CImageIO::WriteRealImage(void **pix, const char *fileName) {
  m_dataSize = sizeof(float_tt);
  m_complexFlag = 0;
  
  WriteData(pix, fileName);
}

/* output format of all images: NeXus/NXem (.nxs, default if HDF5 is available) or the old .img format */
int CImageIO::s_format = -1;

void CImageIO::SetOutputFormat(int format) { s_format = format; }

int CImageIO::OutputFormat() {
  if (s_format < 0) s_format = nxsAvailable() ? FORMAT_NXS : FORMAT_IMG;
  return s_format;
}

/* stem3 builds all file names with the ending .img; with NeXus output they end in .nxs */
std::string CImageIO::FileName(const char *fileName) {
  std::string f(fileName);
  if (OutputFormat() == FORMAT_NXS && f.size() > 4 && f.compare(f.size()-4, 4, ".img") == 0)
    f = f.substr(0, f.size()-4) + ".nxs";
  return f;
}

void CImageIO::WriteData(void **pix, const char *fileName)
{
	m_paramSize = (int)m_params.size();
	m_commentSize = (int)m_comment.size();
	std::string name = FileName(fileName);

	if (OutputFormat() == FORMAT_NXS) {
		NxsImageInfo info;
		info.nx = m_nx; info.ny = m_ny;
		info.complex = m_complexFlag != 0;
		info.dx = m_dx; info.dy = m_dy;
		info.thickness = m_t;
		info.params = m_params;
		info.comment = m_comment;
		if (!nxsWrite(name.c_str(), pix[0], info)) {
			sprintf(m_buf,"WriteData: could not write NeXus file %s\n",name.c_str());
			throw std::runtime_error(m_buf);
		}
		return;
	}

	std::fstream file(name.c_str(), std::ios::out|std::ios::binary);
	if(!file.is_open()) 
	{
		sprintf(m_buf,"WriteData: Could open file %s for writing\n",name.c_str());
		throw std::runtime_error(m_buf);
	}
	/* 56 byte header: 8 ints, 3 doubles */
	int ints[8] = {m_headerSize, m_paramSize, m_commentSize, m_nx, m_ny, m_complexFlag, m_dataSize, m_version};
	double dbls[3] = {m_t, m_dx, m_dy};
	file.write(reinterpret_cast<const char*>(ints), sizeof(ints));
	file.write(reinterpret_cast<const char*>(dbls), sizeof(dbls));
	if (m_paramSize>0)
		file.write(reinterpret_cast<const char*>(&m_params[0]), m_paramSize*sizeof(double));
	file.write(m_comment.c_str(), m_commentSize);
	file.write(reinterpret_cast<char*>(pix[0]), (std::streamsize)m_nx*m_ny*m_dataSize);
	file.close();
}

void CImageIO::ReadHeader(const char *fileName)
{
  std::string name = FileName(fileName);
  size_t len = name.size();
  if (len > 4 && name.compare(len-4, 4, ".nxs") == 0) {
    NxsImageInfo info;
    if (!nxsReadHeader(name.c_str(), &info)) {
      sprintf(m_buf, "Could not read NeXus file %s.\n", name.c_str());
      throw std::runtime_error(m_buf);
    }
    m_nx = info.nx; m_ny = info.ny;
    m_complexFlag = info.complex ? 1 : 0;
    m_dataSize = (int)((info.complex ? 2 : 1)*sizeof(float_tt));
    m_t = info.thickness; m_dx = info.dx; m_dy = info.dy;
    m_params = info.params; m_paramSize = (int)m_params.size();
    m_comment = info.comment; m_commentSize = (int)m_comment.size();
    return;
  }
  FILE *fp;
  if ((fp = fopen(name.c_str(),"rb"))==NULL)
  {
      sprintf(m_buf, "Could not open file %s for reading header.\n",name.c_str());
	  throw std::runtime_error(m_buf);
  }
  int ints[8];
  double dbls[3];
  if (fread(ints, sizeof(int), 8, fp) != 8 || fread(dbls, sizeof(double), 3, fp) != 3) {
    fclose(fp);
    sprintf(m_buf, "Could not read the header of %s.\n", name.c_str());
    throw std::runtime_error(m_buf);
  }
  m_headerSize = ints[0]; m_paramSize = ints[1]; m_commentSize = ints[2];
  m_nx = ints[3]; m_ny = ints[4]; m_complexFlag = ints[5]; m_dataSize = ints[6]; m_version = ints[7];
  m_t = dbls[0]; m_dx = dbls[1]; m_dy = dbls[2];
  fseek(fp, m_headerSize, SEEK_SET);
  if (m_paramSize>0)
    {
      m_params=std::vector<double>(m_paramSize);
      if (fread((void *)&m_params[0],sizeof(double),m_paramSize,fp)) {}
    }
  if (m_commentSize>0)
    {
      std::string c(m_commentSize, '\0');
      if (fread(&c[0], 1, m_commentSize, fp)) {}
      m_comment = c.c_str();
    }
  fclose(fp);
}

void CImageIO::ReadImage(void **pix, int nx, int ny, const char *fileName) 
{
  std::string name = FileName(fileName);
  ReadHeader(fileName);
  if ((m_nx != nx)||(m_ny != ny)) {
    sprintf(m_buf, "readImage: image size mismatch nx = %d (%d), ny = %d (%d)\n", m_nx,nx,m_ny,ny);
    throw std::runtime_error(std::string(m_buf));
  }
  size_t len = name.size();
  if (len > 4 && name.compare(len-4, 4, ".nxs") == 0) {
    if (!nxsRead(name.c_str(), pix[0], nx, ny, m_complexFlag != 0, NULL)) {
      sprintf(m_buf, "Could not read the image in %s\n", name.c_str());
      throw std::runtime_error(std::string(m_buf));
    }
    return;
  }
  FILE *fp = fopen(name.c_str(),"rb");
  if (fp == NULL) {
    sprintf(m_buf, "Could not open file %s for reading\n", name.c_str());
    throw std::runtime_error(std::string(m_buf));
  }
  /* data start after the header, the parameters (doubles) and the comment */
  fseek(fp, m_headerSize + 8L*m_paramSize + m_commentSize, SEEK_SET);
  size_t nRead = fread(pix[0], (size_t)m_dataSize, (size_t)nx*ny, fp);
  fclose(fp);
  if (nRead != (size_t)nx*ny) {
    sprintf(m_buf, "Error while reading data from file %s: %d of %d elements read\n",
            name.c_str(), (int)nRead, nx*ny);
    throw std::runtime_error(std::string(m_buf));
  }
}

/*****************************************************************
 * Image header routines
 ****************************************************************/

void CImageIO::SetComment(std::string comment) 
{
  m_comment = comment;
}

void CImageIO::SetThickness(double thickness)
{
  m_t = thickness;
}

void CImageIO::SetResolution(double resX, double resY)
{
	m_dx = resX;
	m_dy = resY;
}

void CImageIO::SetParams(std::vector<double> params)
{
  m_params=params;
}

void CImageIO::SetParameter(int index, double value)
{
	if (index < m_params.size())
		m_params[index] = value;
	else
		throw std::runtime_error("Tried to set out of bounds parameter.");
}

