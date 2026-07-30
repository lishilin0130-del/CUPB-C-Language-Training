#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#define PI 3.1415926

float *ric(int nt,float dt,float fpeak);
void calp(float *p,float *vx,float *lmda,int nt,float dt,int nx,float dx,float *source);
void calv(float *p,float *vx,float *dens,int nt,float dt,int nx,float dx,float *source);
float *wavelet(int nt,float dt,float f1,float f2,float df);

int main()
{
	int ix,it,nx,nt,ntsnap,isx,igx;
	float dx,dt,fpeak,*p,*vx,*vel,*dens,*lmda,*source,*record,*rt,sx,gx,vtmp,f1,f2,df,T;
	char vfpar[100],vfout[100],filename[100];
	FILE *fp,*fpout;
	
	printf("Please input the filename of parameters:");
	scanf("%s",vfpar);
		
	fp=fopen(vfpar,"r");
	fscanf(fp,"vfout=%s\n",vfout);
	fscanf(fp,"nx=%d\n",&nx);
	fscanf(fp,"dx=%f\n",&dx);
	fscanf(fp,"nt=%d\n",&nt);
	fscanf(fp,"dt=%f\n",&dt);
	fscanf(fp,"fpeak=%f\n",&fpeak);
	fscanf(fp,"sx=%f\n",&sx);
	fscanf(fp,"gx=%f\n",&gx);	
	fscanf(fp,"vtmp=%f\n",&vtmp);
	fscanf(fp,"ntsnap=%d\n",&ntsnap);
	fscanf(fp,"f1=%f\n",&f1);
	fscanf(fp,"f2=%f\n",&f2);
	fscanf(fp,"df=%f\n",&df);	
	fclose(fp);	
	
	printf("ntsnap:%d\n",ntsnap);
	
	p=(float *)malloc(sizeof(float)*nx);
	vx=(float *)malloc(sizeof(float)*nx);
	vel=(float *)malloc(sizeof(float)*nx);
	dens=(float *)malloc(sizeof(float)*nx);
	lmda=(float *)malloc(sizeof(float)*nx);
	source=(float *)malloc(sizeof(float)*nx);
	
	for(ix=0;ix<nx;ix++)
	{
		p[ix]=vx[ix]=vel[ix]=dens[ix]=lmda[ix]=source[ix]=0.;
	}
	 
	for(ix=0;ix<nx;ix++)
	{
		vel[ix]=vtmp;
		dens[ix]=2.;
		lmda[ix]=dens[ix]*vel[ix]*vel[ix];
	 } 
	
	isx=(int)(sx/dx+0.5);
	igx=(int)(gx/dx+0.5);
	
//	rt=ric(nt,dt,fpeak);
	rt=wavelet(nt,dt,f1,f2,df);
	record=(float *)malloc(sizeof(float)*nt);
	for(it=0;it<nt;it++) record[it]=0.;
	
	for(it=0;it<nt;it++)
	{
		for(ix=0;ix<nx;ix++) source[ix]=0.;
		source[isx]=rt[it];
		
		calv(p,vx,dens,nt,dt,nx,dx,source);
		calp(p,vx,lmda,nt,dt,nx,dx,source);
		
		record[it]=p[igx];
		
		if(it%ntsnap==0)
	{
    sprintf(filename,"p.%d.txt",it);
    fpout=fopen(filename,"w");

    for(ix=0;ix<nx;ix++)
    {
        fprintf(fpout,"%.9f\t%.9e\n",
                (double)ix*dx,
                (double)p[ix]);
    }

    fclose(fpout);
	}
	}
	
	fpout=fopen(vfout,"w");
	for(it=0;it<nt;it++)
	{
		fprintf(fpout,"%.9f\t%.9e\n",
            (double)it*dt,
            (double)record[it]);
	}
	fclose(fpout);
	
	return 0;
 } 
 

float *wavelet(int nt,float dt,float f1,float f2,float df)
{
	int nw,iw,it;
	float dw,t,w,*wl,T;
	T=100*dt;
	nw=(int)((f2-f1)/df+1);
	f1*=2.*PI;
	f2*=2.*PI;
	dw=2.*PI*df;
	
	wl=(float *)malloc(sizeof(float)*nt);
	for(it=0;it<nt;it++) wl[it]=0.;
	for(it=0;it<nt;it++)
	{
		t=it*dt-T;
		for(iw=0;iw<nw;iw++)
		{
			w=f1+iw*dw;
			wl[it]+=cos(w*t);
		}
	}
	return wl;
}

void calv(float *p,float *vx,float *dens,int nt,float dt,int nx,float dx,float *source)
{
	int ix;
	float dx1;
	dx1=dt/dx;
	for(ix=1;ix<nx-1;ix++)
	{
		vx[ix]-=(p[ix+1]-p[ix])*dx1/dens[ix];
	}
}



void calp(float *p,float *vx,float *lmda,int nt,float dt,int nx,float dx,float *source)
{
	int ix;
	float dx1;
	dx1=dt/dx;
	for(ix=1;ix<nx-1;ix++)
	{
		p[ix]-=lmda[ix]*(vx[ix]-vx[ix-1])*dx1+source[ix]*dt;
	}
}
 
float *ric(int nt,float dt,float fpeak)
{
	int it,ix;
	float t,tmp1,tmp2;
	float *wl;
	wl=(float *)malloc(sizeof(float)*nt);
	for(it=0;it<nt;it++)
	{
		t=it*dt-1./fpeak;
		tmp1=PI*fpeak*t;
		tmp2=tmp1*tmp1;
		wl[it]=(1-2.*tmp2)*exp(-tmp2);
	}
	return wl;
}
