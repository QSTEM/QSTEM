#include <stdio.h>	/* ANSI C libraries */
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>


#include "stemlib.h"
#include "../lib/memory_fftw3.h"	/* memory allocation routines */
// #include "../lib/tiffsubs.h"	/* file I/O routines in TIFF format */
#include "../lib/readparams.h"
#include "../lib/imagelib_fftw3.h"
#include "stemutil.h"
#include "weblib.h"
// #include "floatdef.h"
// #include "fftw.h"

extern  MULS muls;

void add2Webpage(char *filename) 
{
  char targetDir[128];
  static char *resultPage="results.html";
  // char *strPtr;
  FILE *fp;
  static char resultName[128];
  static char buf[512][256];
  int pos = 0,cx,cy;
  int fileLength,addEnd=0;
  static char systStr[512];
  static char jpgName[128];
  static char tifName[128];
  static char ftpName[128];
  static char Date[16],Time[16];
  time_t caltime;
  struct tm *mytime;

  caltime = time( NULL );
  mytime = localtime( &caltime );
  strftime( Date, 12, "%Y:%m:%d", mytime );
  strftime( Time, 9, "%H:%M:%S", mytime );




  strcpy(targetDir,muls.folder);
  sprintf(resultName,"%s/%s",muls.folder,resultPage);
  strcpy(jpgName,filename);
  jpgName[strlen(filename)-3] = 0;
  strcat(jpgName,"jpg");
  strcpy(tifName,filename);
  tifName[strlen(filename)-3] = 0;
  strcat(tifName,"tif");
  if (muls.imageGamma != 0)
    sprintf(systStr,"showimage %s 4 %g",filename,muls.imageGamma);
  else
    sprintf(systStr,"showimage %s 6",filename);
  system(systStr);
  sprintf(systStr,"convert -crop 70x70+60+60%c -geometry 256x256 %s %s",
		    '%',tifName,jpgName);
  system(systStr);

  // sprintf(systStr,"convert -crop 17%c %s %s",'%',tifName,jpgName);
 /* make it a 256 x 256 jpg file in order to save space */
  /*  sprintf(systStr,"convert -crop17\% -geometry 256x256 %s %s",tifName,jpgName);
      system(systStr);
  */
  /* remove the tif file */
  sprintf(systStr,"rm %s",tifName);
  system(systStr);  
  sprintf(systStr,"mv %s %s/%s",jpgName,targetDir,jpgName);
  system(systStr);
  

  cx = (muls.nx <=512) ? muls.nx : 512;
  cy = (muls.ny <=512) ? muls.ny : 512;

  fileLength = 0;
  fp = fopen(resultName,"r");
  if (fp != NULL) {
  
    while (fgets(buf[pos],256,fp)) {
      pos++;
      if (pos>510) {
	printf("add2Webpage: too many lines in results.html file!\n");
	break;
      }
    }
    fileLength = pos;
    fclose(fp);
  }

  fp = fopen(resultName,"w");
  if (fp == NULL) {
    printf("Cannot open resultsfile - permission denied!\n");
    return;
  }
  if (fileLength == 0) {
    fprintf(fp,"<!doctype html public \"-//w3c//dtd html 4.0 transitional//en\">\n"
	    "<html>\n"
	    "<head>\n"
	    "<meta http-equiv=\"Content-Type\" content=\"text/html; charset=iso-8859-1\">\n"
	    "<meta name=\"description\" content=\"Multislice results\">\n"
	    "<title>Multislice Results</title>\n"
	    "<!-- Background white, links blue (unvisited), navy (visited), red (active) -->\n"
	    "</head>\n"
	    "<body text=\"#000000\" bgcolor=\"#FFFFFF\" link=\"#B00000\"" 
	    " vlink=\"#800505\" alink=\"#A00000\">\n"
	    "<center><h2>Results</h2></center>\n"
	    "<p>\n<hr>\n");
    addEnd = 1;
  }


  for (pos = 0;pos <fileLength;pos++) {
    fputs(buf[pos],fp);
    if (strstr(buf[pos],"<hr>") != NULL) break;
  }
  pos++;
  fprintf(fp,"<p>date: %s  time: %s<br>\n"
	  "Thickness = %g A, v0 = %g keV, runs averaged "
	  "over: %d (chi^2 = %.2g), Gamma: %g %s\n",
	  Date,Time,muls.thickness,muls.v0,muls.avgCount,
	  muls.chisq[abs(muls.avgCount-1)],muls.imageGamma,
	  (muls.imageGamma == 0.0) ? "(logarithmic)" : "" );
  fprintf(fp,"<br>Cs: %g mm, defocus: %g A%s, Aperture: %g mrad, ",
	 muls.Cs*1.0e-7,muls.df0,
	 (muls.Scherzer == 1) ? " (Scherzer)" : 
	  (muls.Scherzer==2) ? " (opt.)":"",
	 muls.alpha);
  fprintf(fp,"T: %gK, TDS: %s\n",muls.tds_temp,(muls.tds) ? "yes" : "no");
  fprintf(fp,"<p><img src=\"%s\" width=\"%d\" height=\"%d\">\n<hr>\n",
	  jpgName,cx,cy); 

  if (addEnd)
    fprintf(fp,"<hr>\n</body>\n</html>\n");
  else
    for (;pos <fileLength;pos++) {
      fputs(buf[pos],fp);
    }
  fclose(fp);

  
  if (muls.webUpdate) {
    sprintf(ftpName,"%s/netrc.add",muls.folder);
    if ((fp=fopen(ftpName,"w")) !=NULL) {    
      fprintf(fp,"mkdir %s\n",targetDir);
      fprintf(fp,"cd %s\n",targetDir);
      fprintf(fp,"lcd %s\n",targetDir);
      fprintf(fp,"bin \n put %s\n",jpgName);
      fprintf(fp,"ascii \n put %s\n",resultPage);
      fprintf(fp,"bye\n\n\n");
      fclose(fp);
      sprintf(systStr,"cat netrc.base %s > ~/.netrc",ftpName);
      system(systStr);
      system("chmod 600 ~/.netrc");
      sprintf(systStr,"ftp -i phyastweb.la.asu.edu");
      system(systStr);
      system("cat netrc.base netrc.end > ~/.netrc");
      system("chmod 600 ~/.netrc");
    }
  }
 
}

char **initColorStr() {
  int i;
  char *number="0123456789ABCDEF";
  char **colorStr;

  colorStr = (char **)any2D(256,7,sizeof(char),"colorStr");
  for (i=0;i<0x100;i++) {
    colorStr[i][0] = colorStr[i][2] = colorStr[i][4] = number[(int)(i / 0x10)];
    colorStr[i][1] = colorStr[i][3] = colorStr[i][5] = number[i % 0x10];
    colorStr[i][6] = '\0';
  }
  return colorStr;
}

float **makeWeightArray(int *nx,int *ny,float dx,float dy,float radius) {
  int printFlag = 1;
  int xmid,ymid,ix,iy;
  double r20,r2,xpos,ypos,rPixel,deltaR;
  float **weightArray;

  *nx = 1+2*(int)(radius/dx+1.0);
  *ny = 1+2*(int)(radius/dy+1.0);
  weightArray = float2D(*nx,*ny,"weightArray");

  xmid = (*nx-1)/2;
  ymid = (*ny-1)/2;
  r20 = radius*radius;
  /* average radius, in case dx != dy */
  rPixel = sqrt((dx+dy)*(dx+dy)/4.0);

  for (ix=0;ix<*nx;ix++) for (iy=0;iy<*ny;iy++) {
    xpos = (ix-xmid)*dx;
    ypos = (iy-ymid)*dy;
    r2 = xpos*xpos+ypos*ypos;
    if (r2 <= r20)
      weightArray[ix][iy] = 1.0;
    else {
      deltaR = sqrt(r2)-sqrt(r20);
      if (deltaR >= rPixel)
	weightArray[ix][iy] = 0.0;
      else 
	weightArray[ix][iy] = 1.0-fabs(deltaR/rPixel);
    }
  }
  if (printFlag) {
    printf("** Weight Array (%d x %d, radius=%gA): \n"
	   "**********************************\n",*nx,*ny,radius);
    for (iy=0;iy<*ny;iy++) {
      for (ix=0;ix<*nx;ix++) {
	printf("%8.2f",weightArray[ix][iy]);
      }
      printf("\n");
    }
  }

  return weightArray;
}

/* This function's return parameter is a pointer to the source-size integrated image 
*/
real **makeIntImage(int **iImage, real **fImage,int nx,int ny,real *rmin,real *rmax) {
  int ix,iy,iwx,iwy,iposx,iposy;
  double dx,dy,area;
  static real **tempImage=NULL;
  static int old_nx=0,old_ny=0,weightX,weightY;
  static float **weightArray = NULL;

  /* first we will perform the averaging over pixels,
   * then we can copy the array to an integer array
   */
  if ((nx != old_nx) || (ny != old_ny)) {
    if (tempImage != NULL) free(tempImage[0]);
    tempImage = float2D(nx,ny,"tempImage");    
  }
  dx = (muls.scanXStop-muls.scanXStart)/(double)nx;
  dy = (muls.scanYStop-muls.scanYStart)/(double)ny;
  /* create the array of weights for the source averaging */
  if (weightArray == NULL)
    weightArray = makeWeightArray(&weightX,&weightY,dx,dy,muls.sourceRadius);

  for (ix = 0;ix<nx;ix++) for (iy=0;iy<ny;iy++) {
    tempImage[ix][iy] = 0.0;
    area = 0.0;
    for (iwx = 0;iwx<weightX;iwx++) for (iwy = 0;iwy<weightY;iwy++) {
      iposx = ix-(weightX-1)/2+iwx;
      iposy = iy-(weightY-1)/2+iwy;
      if ((iposx >=0) && (iposx < nx) &&(iposy >=0) && (iposy < ny)) {
	tempImage[ix][iy] += weightArray[iwx][iwy]*fImage[iposx][iposy];
	area += weightArray[iwx][iwy];
      }
    }
    if (area > 0.0) {
      tempImage[ix][iy] = tempImage[ix][iy]/area;
    }
  }
  
  *rmin = tempImage[0][0];
  *rmax = *rmin;
 
  for (ix=0;ix<nx;ix++) for (iy=0;iy<ny;iy++) {
    if (*rmax < tempImage[ix][iy]) *rmax = tempImage[ix][iy];
    if (*rmin > tempImage[ix][iy]) *rmin = tempImage[ix][iy];
  }
  for (ix=0;ix<nx;ix++) for (iy=0;iy<ny;iy++) {
    if (*rmax > *rmin) {
      iImage[ix][iy] = (int)((tempImage[ix][iy] - *rmin)/(*rmax-*rmin)*255.0);
      if (iImage[ix][iy] < 0) {
	printf("Warning: integer image <0\n");
	iImage[ix][iy] = 0;
      }
      if (iImage[ix][iy] > 255) {
	printf("Warning: integer image >255\n");
	iImage[ix][iy] = 255;
      }
    }
    else
      iImage[ix][iy] = 0;
  }
  return tempImage;
}

/* This function will print a energy distribution plot on the webpage */

#define BINNUM 15
void showEnergySpread(FILE *fp)
{
  int i,j,cx=13,cy=20,index;
  static int maxHeight=0;
  static double max = 0.0;
  static int *binArray=NULL;
  static int **binValues=NULL;

  if (muls.avgRuns < 2)
    return;


  if (binArray == NULL) {
    binArray = (int *)malloc(BINNUM*sizeof(int));
    for (i=0;i<BINNUM;i++) binArray[i] = 0;

    for (i=0;i<muls.avgRuns;i++) {
      if (fabs(muls.dE_EArray[i]) > max) max = fabs(muls.dE_EArray[i]);
    }
    
    binValues = int2D(BINNUM,muls.avgRuns,"binValues");
    /* for (i=0;i<=muls.avgCount;i++) */
    for (i=0;i<muls.avgRuns;i++) {
      // printf("dE/E[%d]: %geV\n",i,muls.dE_EArray[i]*muls.v0*1e3);
      index = (int)((muls.dE_EArray[i]+max)/max*(double)(BINNUM-1)/2.0+0.5);
      if (index <0) index = 0;
      if (index >= BINNUM) index = BINNUM-1;
      binArray[index]++;
      binValues[index][binArray[index]-1] = i; 
      if (binArray[index] > maxHeight) maxHeight = binArray[index];
    }
    
  }

  /*************************************************************************
   * Setup Table: 
   */

  fprintf(fp,"<p>dE: -%.2f .. %.2feV<br><br>\n",
	  muls.v0*max*1.0e3,muls.v0*max*1.0e3);
  fprintf(fp,"<table cellpadding=\"0\" cellspacing=\"0\" border=\"1\">\n"
	  "<tbody> \n");  

  fprintf(fp,"<tr valign=\"Top\">\n");
  for (i=maxHeight;i>0;i--) {
    if (i>0) fprintf(fp,"<tr valign=\"Top\">\n");
    for (j = 0;j<BINNUM;j++) {
      if (i > binArray[j])
	fprintf(fp,"<td valign=\"Top\"  width=\"%d\" bgcolor=\"#99FF99\" >\n"
		"<img src=\"../pixel_matte.gif\" " 
		"alt=\"\"  align=\"Top\" width=\"%d\" height=\"%d\""
		" border=0></a></td>\n",
		cx,cx,cy);
      else {
	index = binValues[j][i-1];
	fprintf(fp,"<td valign=\"Top\"  width=\"%d\" bgcolor=\"#AA0000\" >\n"
		"<a href=\"probePlot_%d.jpg\""
		"onMouseOver=\"changeImages('probePlot', 'probePlot_%d');" 
		"changeImages('dE_%d', 'pixel_highlight');\""
		"onMouseOut=\"changeImages('dE_%d', 'pixel_normal');\">\n"
		"<img name=\"dE_%d\" src=\"../pixel_matte.gif\" " 
		"alt=\"dE = %.2feV\"  align=\"Top\" width=\"%d\" height=\"%d\""
		" border=0></a>"
		"</td>\n",
		cx,index,index,index,index,index,muls.dE_EArray[index]*muls.v0*1.0e3,cx,cy);
      }
    } /* end of j=0 ... */
    fprintf(fp,"</tr>\n\n");
  } /* end of iy=0 ... */
  fprintf(fp,"<tr valign=\"Top\" >\n");

  for (j = 0;j<BINNUM;j++) {
    fprintf(fp,"<td valign=\"Top\"  width=\"%d\" bgcolor=\"#000000\" >\n"
	    "<img src=\"../pixel_matte.gif\" " 
	    "alt=\"\"  align=\"Top\" width=\"%d\" height=\"%d\""
	    " border=0></a></td>\n",
	    cx,cx,5);
  }



  /*  fprintf(fp,"<td colspan=%d><hr></td></tr>",BINNUM); */
  fprintf(fp,"</tr></tbody></table>\n");
 
}
#undef BINNUM

void add2STEMWebpage() 
{
  int ix,iy,nx,ny,i;
  int diffPatX = 256,diffPatY = 256;
  static char *resultPage="results.html";
  FILE *fp;
  static char resultName[64];
  int cx,cy;
  static char systStr[256];
  static char ftpName[64];
  static char Date[16],Time[16];
  time_t caltime;
  struct tm *mytime;
  static char **colorStr = NULL;
  static int **image = NULL;
  real rmin,rmax,intensity,**tempImage;
  // char targetDir[64];
  // char *strPtr;
  // static char buf[512][256];
  // int fileLength,addEnd=0;
  // static char jpgName[64];


  nx = muls.scanXN;
  ny = muls.scanYN;
  cx = 20;  /* pixelsize in active STEM image */
  cy = 20;
  printf("Creating webpage for %d x %d STEM image\n",nx,ny);
  if ((image == NULL) || (colorStr == NULL)){
    colorStr = initColorStr();
    image = int2D(nx,ny,"html image");
  }

  

  /* The 20 x 20 pixel images were created using 
     convert -geometry 20x20 -fill red -colors 256 -draw \
     'color 0,0 reset' diff.jpg pixel_red.gif
     and
     convert -geometry 20x20 -matte -colors 256 -draw \
     'color 0,0 reset' diff.jpg pixel_matte.gif
     convert -geometry 20x20 -fill grey -colors 256 -draw \
     'color 0,0 reset' diff.jpg pixel_grey.gif
  */

  caltime = time( NULL );
  mytime = localtime( &caltime );


  strftime( Date, 12, "%m/%d/%Y", mytime );
  strftime( Time, 9, "%H:%M:%S", mytime );
  // printf("Date: %s Time: %s\n",Date,Time);

  /*
  strcpy(targetDir,muls.folder);
  strcpy(jpgName,filename);
  jpgName[strlen(filename)-3] = 0;
  strcat(jpgName,"jpg");
  sprintf(systStr,"showimage %s 12 %g",filename,muls.imageGamma);
  system(systStr);
  sprintf(systStr,"mkdir %s",targetDir);
  system(systStr);
  sprintf(systStr,"mv %s %s/%s",jpgName,targetDir,jpgName);
  system(systStr);
  */


  sprintf(resultName,"%s/%s",muls.folder,resultPage);
  fp = fopen(resultName,"w");
  if (fp == NULL) {
    printf("Cannot open html file %s displaying the results - permission denied!\n",
	   resultName);
    return;
  }
  fprintf(fp,"<!doctype html public \"-//w3c//dtd html 4.0 transitional//en\">\n"
	  "<html>\n"
	  "<head>\n"
	  "<meta http-equiv=\"Content-Type\" content=\"text/html; charset=iso-8859-1\">\n"
	  "<meta name=\"description\" content=\"Multislice results\">\n"
	  "<title>STEM calculation</title>\n"
	  "<!-- Background white, links blue (unvisited), navy (visited), "
	  "red (active) -->\n");

  /************************************************************************
   * the Java Script
   */
  fprintf(fp,"<script language=\"JavaScript\">\n <!-- \nif (document.images) {");
  for (ix = 0;ix<nx;ix++) for(iy=0;iy<ny;iy++) {
    fprintf(fp,"image_%d_%d = new Image();\n"
	    "image_%d_%d.src = \"diffAvg_%d_%d_%d.jpg\";\n",
	    ix,iy,ix,iy,ix,iy,muls.avgCount);
  }
  for (ix=0;ix<muls.avgRuns;ix++)
    fprintf(fp,"probePlot_%d = new Image();\n"
	    "probePlot_%d.src = \"probePlot_%d.jpg\";\n",
	    ix,ix,ix);
    

  fprintf(fp,"pixel_highlight = new Image();\n"
	  "pixel_highlight.src = \"../pixel_red.gif\";\n");
  fprintf(fp,"pixel_normal = new Image();\n"
	  "pixel_normal.src = \"../pixel_matte.gif\";\n}\n");
  /* The changeImage function: */
  fprintf(fp,"function changeImages() {\n"
	  "if (document.images) {\n"
	  "  for (var i=0; i<changeImages.arguments.length; i+=2) {\n"
	  "    document[changeImages.arguments[i]].src = "
	  "eval(changeImages.arguments[i+1] + \".src\");\n  }\n}\n}\n "
	  "// -->\n</script>\n </head> \n\n ");
  /*
   * End of Java script
   ***********************************************************************/

  /************************************************************************
   * HTML Body
   */
  fprintf(fp,"<body text=\"#000000\" bgcolor=\"#FFFFFF\" link=\"#B00000\"" 
	  " vlink=\"#800505\" alink=\"#A00000\">\n"
	  "<table cellpadding=0 cellspacing=0 border=0 align=\"center\">\n"
	  "<tbody> \n" 
	  "<tr><td colspan=3 align=\"center\"><h2>STEM Results from %s </h2>\n"
	  "<p><hr>\n</td></tr>\n"
	  "\n",Date);
  fprintf(fp,"<tr><td bgcolor=\"#009900\" colspan=3 align=\"center\">\n"
	  "This page has been created automatically by the program STEM<br>\n"
	  "It shows a simulated STEM image for the parameters shown below.<br>\n"
	  "The STEM images are active image maps, holding the curser over any"
	  " of the pixels will display the full diffraction pattern at that position.<br>\n"
	  "The diffraction patterns are displayed on a logarithmic scale, "
	  "they are also reduced in size to save disk space and reduce the download time.<br>\n"
	  "This page will be updated automatically as soon as more calculated images "
	  "can be averaged over.<br>\n"
	  "<p></td></tr>\n\n");

  fprintf(fp,"<tr><td colspan=3 align=\"left\"><hr>\n"
	  "<p>date: %s  time: %s<br>\n"
	  "Thickness = %g A, v0 = %g keV, runs averaged "
	  "over: %d, "
	  /* "(chi^2 = %.2g), " */
	  "Gamma: %g %s\n",
	  Date,Time,muls.thickness,muls.v0,muls.avgCount+1,
	  /* muls.chisq[abs(muls.avgCount-1)], */
	  muls.imageGamma,
	  (muls.imageGamma == 0.0) ? "(logarithmic)" : "" );
  fprintf(fp,"<br>Cs: %g mm, C5: %gmm, Cc: %gmm, defocus: %g A%s<br>\n",
	 muls.Cs*1.0e-7,muls.C5*1.0e-7,muls.Cc*1.0e-7,muls.df0,
	 (muls.Scherzer == 1) ? " (Scherzer)" : 
	  (muls.Scherzer==2) ? " (opt.)":"");
  fprintf(fp,"Aperture: %g mrad, Source diameter: %g A, ", 
	 muls.alpha,muls.sourceRadius*2.0);
  fprintf(fp,"T: %gK, TDS: %s <br>\n",muls.tds_temp,(muls.tds) ? "yes" : "no");
  fprintf(fp,"scan region: X=%6.2f...%6.2fA, Y=%6.2f...%6.2fA, (%4.2f x %4.2fA resolution)<br>\n",
	  muls.scanXStart,muls.scanXStop,muls.scanYStart,muls.scanYStop,
	  (muls.scanXStop-muls.scanXStart)/(float)nx,
	  (muls.scanYStop-muls.scanYStart)/(float)ny);
  fprintf(fp,"wave function: size=%d x %d pixels, %6.2f x %6.2fA<b>\n",
	  muls.nx,muls.ny,muls.nx*muls.resolutionX,muls.ny*muls.resolutionY);
  fprintf(fp,"<p><br><br></td></tr>\n");
  /***************************************************************************
   * Setup the table
   */
  fprintf(fp," <tr valign=\"Top\"> \n"
	  "<td valign=\"Top\" align=\"center\">\n");
  /* "<td valign=\"Top\" width=\"%d\" height=\"%d\" \n",nx*cx,ny*cy); */
  fprintf(fp,"<table cellpadding=\"0\" cellspacing=\"0\" border=\"0\">\n"
	  "<tbody> \n");  
  /****************************************************************************
   * Display the STEM image
   */
  /**********************************************************
   * copy STEM image to integer image
   * While we are doing that we also take the source size into account
   * by averaging over neighboring pixels
   *
   */
  
  for (i=0;i<muls.detectorNum;i++) {
    tempImage = makeIntImage(image,muls.detectors[i].image,nx,ny,&rmin,&rmax);
    fprintf(fp,"<tr valign=\"Top\"> <td rowspan=%d align=\"left\">\n",ny+2); 
    fprintf(fp,"<br>Detector %d: <br>Ri=%6.2fmrad<br>\nRo=%6.2fmrad<br>\n"
	    "Rvalue: %6.2f%c<br>\n",
	    i+1,muls.detectors[i].rInside,muls.detectors[i].rOutside,
	    100.0*muls.detectors[i].error/rmax,'%');
    if ((muls.detectors[i].shiftX != 0) || (muls.detectors[i].shiftY != 0))
      fprintf(fp,"dx=%d, dy=%d<br>\n",(int)muls.detectors[i].shiftX,
	      (int)muls.detectors[i].shiftY); 
    fprintf(fp,"</td>\n");
    fprintf(fp,"<tr valign=\"Top\">\n");
    for (iy=0;iy<ny;iy++) {
      if (iy>0) fprintf(fp,"<tr valign=\"Top\">\n");
      for (ix = 0;ix<nx;ix++) {
	if ((rmax == 0) || (muls.avgCount < 0))
	  intensity = 0.0;
	else
	  intensity = 100.0*tempImage[ix][iy]/rmax;
	fprintf(fp,"<td valign=\"Top\"  width=\"%d\" bgcolor=\"#%s\" >\n"
		"<a href=\"diffAvg_%d_%d_%d.jpg\""
		"onMouseOver=\"changeImages('imageDiffPat', 'image_%d_%d');" 
		"changeImages('pixel_%d_%d_%d', 'pixel_highlight');\""
		"onMouseOut=\"changeImages('pixel_%d_%d_%d', 'pixel_normal');\">\n"
		"<img name=\"pixel_%d_%d_%d\" src=\"../pixel_matte.gif\" " 
		"title=\"Intensity %5.2f%c\"  alt=\"Intensity %5.2f%c\" "
		"align=\"Top\" width=\"%d\" height=\"%d\""
		" border=0></a></td>\n",
		cx,colorStr[image[ix][iy]],ix,iy,muls.avgCount,ix,iy,ix,iy,i,ix,iy,
		i,ix,iy,i,intensity,'%',intensity,'%',cx,cy);
      } /* end of ix=0 ... */
      fprintf(fp,"</tr>\n\n");
    } /* end of iy=0 ... */
    fprintf(fp,"<tr valign=\"Top\">\n");
    for (ix = 0;ix<nx;ix++)
      fprintf(fp,"<td valign=\"Top\"  width=\"%d\" bgcolor=\"#FFFFFF\"></td>\n",cx); 
    fprintf(fp,"<tr><td colspan=%d><hr></td></tr>",nx+1);
  } /* end of loop through different detectors */

  /***************************************************************************
   * End of STEM image table, spacer, and diffraction pattern column
   */
  fprintf(fp,"</tbody></table>\n");
  fprintf(fp,"<p>\n");
  fprintf(fp,"<img name=\"structure\" src=\"structure.jpg\" " 
	  "title=\"Structure Model\"  align=\"Right\" border=1>\n<br><p>\n");

  fprintf(fp,"</td>\n <td width=30> \n </td> <td width=%d>\n",diffPatX);

  /***************************************************************************
   * Display the diffraction patterns
   */
  fprintf(fp,"<img name=\"imageDiffPat\" src=\"diffAvg_0_0_%d.jpg\"\n" 
	  "title=\"Diffraction pattern, log scale\"\n"
	  "width=\"%d\" height=\"%d\" border=0>",muls.avgCount,diffPatX,diffPatY);
  /***************************************************************************
   * show the probe cross section
   */
  fprintf(fp,"<br><p><br>\n"
	  "<img name=\"probePlot\" src=\"probePlot_0.jpg\"\n" 
	  "title=\"STEM probe, cross section\"\n"
	  "border=0>");
  /***************************************************************************
   * show the energy spread distribution
   */
  showEnergySpread(fp);


  /***************************************************************************
   * close the table, and the html document
   */
  fprintf(fp,"</tr> \n </tbody> \n </table> \n <br>"
	  "<center>\n"
	  "<FONT COLOR=\"#006300\"><A HREF=\"mailto:koch@mf.mpg.de\">"
	  "koch@mf.mpg.de</A></FONT><p>\n"
	  "</center>\n </body>\n </html>");

  /* Finally close the html file */
  fclose(fp);

  /************************************************************
   * Now we need to update the web page on the server
   * In order to do that we need to set up an automated login script 
   * for the ftp transfer.  This script has to be stored in ~/.netrc
   */
  if (muls.webUpdate) {   
    sprintf(ftpName,"%s/netrc.add",muls.folder);
    if ((fp=fopen(ftpName,"w")) !=NULL) {    
      fprintf(fp,"mkdir %s\n",muls.folder);
      fprintf(fp,"cd %s\n",muls.folder);
      fprintf(fp,"lcd %s\n",muls.folder);
      fprintf(fp,"mdel *.jpg\n");
      fprintf(fp,"bin \n mput *.jpg\n");
      fprintf(fp,"ascii \n put %s\n",resultPage);
      fprintf(fp,"bye\n\n\n");
      fclose(fp);
      sprintf(systStr,"cat netrc.base %s > ~/.netrc",ftpName);
      system(systStr);
      system("chmod 600 ~/.netrc");
      sprintf(systStr,"ftp -i phyastweb.la.asu.edu");
      system(systStr);
      system("cat netrc.base netrc.end > ~/.netrc");
      system("chmod 600 ~/.netrc");
    }
  }
}

void drawCircle(real **image,int nx,int ny,real dx,real dy, 
		real posX,real posY,real radius,real color)
{
  int nposX,nposY;
  real dposX,dposY,r2;

  r2 = radius*radius;

  for (dposX=-radius;dposX<=radius;dposX+=dx) 
    for (dposY=-radius;dposY<=radius;dposY+=dy) 
      {
	if (dposX*dposX+dposY*dposY <=r2) {
	  nposX = (int)((posX+dposX)/dx+0.5);
	  nposY = (int)((posY+dposY)/dy+0.5);  
	  if ((nposX>=0) && (nposX <nx) &&
	      (nposY>=0) && (nposY <ny))
	    image[nposX][nposY] = color;
	}
      }
}

/***************************************************************
 * This function will produce a jpg image of the structure seen 
 * in the STEM images
 */

#define SLAB_THICKNESS 300.0
void drawStructure()
{
  real **image=NULL,dx,dy;
  int nx,ny,ix,iy,iatom,natom;
  char systStr[512];
  static imageStruct *header = NULL;
 

  nx = muls.scanXN*20;
  ny = muls.scanYN*20;
  dx = (muls.scanXStop-muls.scanXStart)/(real)nx;
  dy = (muls.scanYStop-muls.scanYStart)/(real)ny;

  if (dx < 1) dx = 1.0f;
  if (dy < 1) dy = 1.0f;

  // printf("nx: %d, ny: %d\n",nx,ny);
  image = float2D(nx,ny,"structure");
  for (ix=0;ix<nx;ix++) for (iy=0;iy<ny;iy++) image[ix][iy] = 1;

  /********************************************************
   * sort the atoms in z-order, so we don't have to look 
   * at all of them
   */
  qsort(muls.atoms,muls.natom,sizeof(atom),atomCompare);

  /* seek for the last atom that is still within the slab
   */
  for (natom=0;natom<muls.natom;natom++)
    if (muls.atoms[natom].z > SLAB_THICKNESS)
      break;
  /* start at the last atom and work our way up to zero
   */
  for (iatom=natom-1;iatom>=0;iatom--) {  
    if ((muls.atoms[iatom].x >= muls.scanXStart-1.0) &&
	(muls.atoms[iatom].x <= muls.scanXStop+1.0))
      if ((muls.atoms[iatom].y >= muls.scanYStart-1.0) &&
	  (muls.atoms[iatom].y <= muls.scanYStop+1.0)) {
	drawCircle(image,nx,ny,dx,dy,
		   muls.atoms[iatom].x-muls.scanXStart,
		   muls.atoms[iatom].y-muls.scanYStart,
		   0.5f,0.0f);
	drawCircle(image,nx,ny,dx,dy,
		   muls.atoms[iatom].x-muls.scanXStart,
		   muls.atoms[iatom].y-muls.scanYStart,
		   0.44f,0.1f);
	drawCircle(image,nx,ny,dx,dy,
		   muls.atoms[iatom].x-muls.scanXStart,
		   muls.atoms[iatom].y-muls.scanYStart,
		   0.40f,0.2f);
	drawCircle(image,nx,ny,dx,dy,
		   muls.atoms[iatom].x-muls.scanXStart,
		   muls.atoms[iatom].y-muls.scanYStart,
		   0.34f,0.3f);	
	drawCircle(image,nx,ny,dx,dy,
		   muls.atoms[iatom].x-muls.scanXStart,
		   muls.atoms[iatom].y-muls.scanYStart,
		   0.28f,0.4f);	
	drawCircle(image,nx,ny,dx,dy,
		   muls.atoms[iatom].x-muls.scanXStart,
		   muls.atoms[iatom].y-muls.scanYStart,
		   0.2f,0.5f);	
	drawCircle(image,nx,ny,dx,dy,
		   muls.atoms[iatom].x-muls.scanXStart,
		   muls.atoms[iatom].y-muls.scanYStart,
		   0.1f,0.6f);		
	drawCircle(image,nx,ny,dx,dy,
		   muls.atoms[iatom].x-muls.scanXStart,
		   muls.atoms[iatom].y-muls.scanYStart,
		   0.05f,0.8f);		
      } /* end of if x,y,z in boundaries */
  } /* end of for iatom=0 .. natom loop */	  

  // writeRealImage_old(image,nx,ny,SLAB_THICKNESS,"structure.img");
  if (header == NULL) header = makeNewHeaderCompact(0,nx,ny,SLAB_THICKNESS,dx,dy,0,NULL,"structure model");
  sprintf(systStr,"%s/structure.img",muls.folder);
  writeRealImage((void **)image,header,systStr,sizeof(real));
#ifndef WIN32
  sprintf(systStr,"showimage %s/structure.img 12",muls.folder);
  system(systStr);
  sprintf(systStr,"convert  %s/structure.tif %s/structure.jpg",muls.folder,muls.folder);
  system(systStr);
#endif
}
#undef SLAB_THICKNESS

void makeSTEMPendelloesungPlot() {
  int i,ix,iy,nx,ny,npix,tCount,tTest;
  int iposx,iposy, iwx,iwy;
  real rmin,rmax,x;
  float param[64];
  char fileName[32],datetime[32];
  static float **image=NULL;
  static int nx_old=0,ny_old=0;
  double area; // t
  static real **tempImage=NULL;
  static int weightX,weightY;
  static float **weightArray = NULL;
  FILE *fp1,*fp2,*fp;

  nx = (muls).scanXN;
  ny = (muls).scanYN;

  /* create the array of weights for the source averaging */
  if (weightArray == NULL)
    weightArray = makeWeightArray(&weightX,&weightY,
				  (muls.scanXStop-muls.scanXStart)/(double)nx,
				  (muls.scanYStop-muls.scanYStart)/(double)ny,
				  muls.sourceRadius);

  if ((nx !=nx_old) || (ny!=ny_old) || (image == NULL)) {
    if (image != NULL) {
      free(image[0]);
      free(image);
    }
    image = (float **)malloc(nx*sizeof(float *));
    image[0] = (float *)malloc(nx*ny*sizeof(float));
    for (i=0;i<nx;i++) image[i] = &(image[0][i*ny]);
    if (tempImage != NULL) {
      free(tempImage[0]);
      free(tempImage);
    }
    tempImage = float2D(nx,ny,"tempImage");    
    nx_old = nx;
    ny_old = ny;
  }

  /* open the file that will receive the data */
  sprintf(fileName,"%s/maxValue.dat",(muls).folder);
  if ((fp1=fopen(fileName,"w")) == NULL)
    return;

  sprintf(fileName,"%s/contrast.dat",(muls).folder);
  if ((fp2=fopen(fileName,"w")) == NULL)
    return;

  /*
  fprintf(fp1,"t(A)\t");
  fprintf(fp2,"t(A)\t");
  for (i=0;i<muls.detectorNum;i++) {
    fprintf(fp1,"%s\t",muls.detectors[i].name);
    fprintf(fp2,"%s\t",muls.detectors[i].name);    
  }
  fprintf(fp1,"\n");
  fprintf(fp2,"\n");  
  */

  /* test all thicknesses that we can find */
  tCount  = -1;
  for (tTest = 1; tTest <= (int)(muls.thickness+0.5);tTest++) { 
    for (i=0;i<muls.detectorNum;i++) {
      sprintf(fileName,"%s/%s_%d.tif",muls.folder,muls.detectors[i].name,tTest);
      
      if ((fp=fopen(fileName,"r")) ==  NULL) break;
      fclose(fp);

      if(topenFloat(fileName) != 1 ) break;      
      if(treadFloatPix(image, (long)nx,(long)ny, 
		       &npix, datetime,param) != 1) break;     
      tclose();
      if (i == 0) {
	tCount++;
	fprintf(fp1,"%5d\t",tTest);
	fprintf(fp2,"%5d\t",tTest);
      }

      for (ix = 0;ix<nx;ix++) for (iy=0;iy<ny;iy++) {
	tempImage[ix][iy] = 0.0;
	area = 0.0;
	for (iwx = 0;iwx<weightX;iwx++) for (iwy = 0;iwy<weightY;iwy++) {
	  iposx = ix-(weightX-1)/2+iwx;
	  iposy = iy-(weightY-1)/2+iwy;
	  if ((iposx >=0) && (iposx < nx) &&(iposy >=0) && (iposy < ny)) {
	    tempImage[ix][iy] += weightArray[iwx][iwy]*image[iposx][iposy];
	    area += weightArray[iwx][iwy];
	  }
	}
	if (area > 0.0) {
	  tempImage[ix][iy] = tempImage[ix][iy]/area;
	}
      }

      rmin = tempImage[0][0];
      rmax = rmin;
      for( ix=0; ix<nx; ix++)  for( iy=0; iy<ny; iy++) {
	x =  tempImage[ix][iy];
	if( x < rmin ) rmin = x;
	if( x > rmax ) rmax = x;
      }
      fprintf(fp1,"%g\t",rmax);
      if (rmin > 0) fprintf(fp2,"%g\t",rmax/rmin);
      else fprintf(fp2,"0.00\t");
      if (i==muls.detectorNum-1) {
	fprintf(fp1,"\n");
	fprintf(fp2,"\n");
      }
    } /* end of loop through detectors */
  } /* end of thickness testing loop */
  fclose(fp1);
  fclose(fp2);
  printf("Pendelloesung data files created\n");
}
