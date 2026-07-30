#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#define PI 3.1415926

float *ric(int nt,float dt,float fpeak);
void calp(float **p,float **vx,float **vz,int nx,float dx,int nz,float dz,
float **lmda,float dt,float **source);
void calv(float **p,float **vx,float **vz,int nx,float dx,int nz,float dz,
float **dens,float dt,float **source);

int main()
{
	char vfout[100],vfpar[100],filename[100];
	int nx,nz,nt,ix,iz,it,isx,isz,igz,ntsnap;
	float dx,dz,dt,fpeak,sx,sdepth,gdepth,vtmp;
	float cx,cz,radius,vout,vin,dout,din;
	float x,z,r2;
	float **p,**vx,**vz,**dens,**vel,**lmda,**source,**record,*rt;
	FILE *fp,*fpout;
	
	printf("Please input the filename of parameters:");
	scanf("%s",vfpar);	
	
	fp=fopen(vfpar,"r");
	fscanf(fp,"vfout=%s\n",vfout);
	fscanf(fp,"nx=%d\n",&nx);
	fscanf(fp,"nz=%d\n",&nz);
	fscanf(fp,"dx=%f\n",&dx);
	fscanf(fp,"dz=%f\n",&dz);
	fscanf(fp,"nt=%d\n",&nt);
	fscanf(fp,"dt=%f\n",&dt);
	fscanf(fp,"fpeak=%f\n",&fpeak);
	fscanf(fp,"sx=%f\n",&sx);
	fscanf(fp,"sdepth=%f\n",&sdepth);
	fscanf(fp,"gdepth=%f\n",&gdepth);
	fscanf(fp,"cx=%f\n",&cx);
	fscanf(fp,"cz=%f\n",&cz);
	fscanf(fp,"radius=%f\n",&radius);
	fscanf(fp,"vout=%f\n",&vout);
	fscanf(fp,"vin=%f\n",&vin);
	fscanf(fp,"dout=%f\n",&dout);
	fscanf(fp,"din=%f\n",&din);
	fscanf(fp,"vtmp=%f\n",&vtmp);
	fscanf(fp,"ntsnap=%d\n",&ntsnap);	
	fclose(fp);
	
	vel=(float **)malloc(sizeof(float *)*nx);
	dens=(float **)malloc(sizeof(float *)*nx);
	lmda=(float **)malloc(sizeof(float *)*nx);
	p=(float **)malloc(sizeof(float *)*nx);
	vx=(float **)malloc(sizeof(float *)*nx);
	vz=(float **)malloc(sizeof(float *)*nx);
	source=(float **)malloc(sizeof(float *)*nx);
	record=(float **)malloc(sizeof(float *)*nx);
	
	for(ix=0;ix<nx;ix++)	
	{
		vel[ix]=(float *)malloc(sizeof(float)*nz);
		dens[ix]=(float *)malloc(sizeof(float)*nz);
		vx[ix]=(float *)malloc(sizeof(float)*nz);
		vz[ix]=(float *)malloc(sizeof(float)*nz);
		lmda[ix]=(float *)malloc(sizeof(float)*nz);
		p[ix]=(float *)malloc(sizeof(float)*nz);
		source[ix]=(float *)malloc(sizeof(float)*nz);
		record[ix]=(float *)malloc(sizeof(float)*nt);				
		
		for(iz=0;iz<nz;iz++)
	{
		p[ix][iz]=vel[ix][iz]=dens[ix][iz]=lmda[ix][iz]
		=vx[ix][iz]=vz[ix][iz]=source[ix][iz]=0.;
		
		for(it=0;it<nt;it++) record[ix][it]=0.;
	}
	}
	
	for(ix=0;ix<nx;ix++)
	{
		for(iz=0;iz<nz;iz++)
		{
			x=ix*dx;
			z=iz*dz;
			r2=(x-cx)*(x-cx)+(z-cz)*(z-cz);

			if(r2<=radius*radius)
			{
				vel[ix][iz]=vin;
				dens[ix][iz]=din;
			}
			else
			{
				vel[ix][iz]=vout;
				dens[ix][iz]=dout;
			}
		}
	}
	
	for(ix=0;ix<nx;ix++)
	for(iz=0;iz<nz;iz++)
	lmda[ix][iz]=dens[ix][iz]*vel[ix][iz]*vel[ix][iz];
	
	rt=ric(nt,dt,fpeak);
	isx=(int)(sx/dx+0.5);
	isz=(int)(sdepth/dz+0.5);
	igz=(int)(gdepth/dz+0.5);
	
	for(it=0;it<nt;it++)
	{
		for(ix=0; ix<nx; ix++)
        for(iz=0; iz<nz; iz++)
            source[ix][iz] = 0.0;
		if(it%100==0) printf("it:%d,nt:%d\n",it,nt);
		source[isx][isz]=rt[it];
		calp(p,vx,vz,nx,dx,nz,dz,lmda,dt,source);
		calv(p,vx,vz,nx,dx,nz,dz,dens,dt,source);
		
		for(ix=0;ix<nx;ix++)
		record[ix][it]=p[ix][igz];
		
		if(it%ntsnap==0)
		{
			sprintf(filename,"p.%d.bin",it);
			fpout=fopen(filename,"wb");
			for(ix=0;ix<nx;ix++)
			fwrite(p[ix],sizeof(float),nz,fpout);
			fclose(fpout);
		}
	}
	fpout=fopen(vfout,"wb");
	for(ix=0;ix<nx;ix++)
	fwrite(record[ix],sizeof(float),nt,fpout);	
	fclose(fpout);	
 
	return 0;
}

void calp(float **p,float **vx,float **vz,int nx,float dx,int nz,float dz,
float **lmda,float dt,float **source)
{
	int ix,iz;
	float dx1,dz1;
	dx1=dt/dx;
	dz1=dt/dz;
	
	for(ix=1;ix<nx;ix++)
	for(iz=1;iz<nz;iz++)
	{
		p[ix][iz]-=lmda[ix][iz]*((vx[ix][iz]-vx[ix-1][iz])*dx1+
		((vz[ix][iz]-vz[ix][iz-1])*dz1))+source[ix][iz]*dt;
	}
}

void calv(float **p,float **vx,float **vz,int nx,float dx,int nz,float dz,
float **dens,float dt,float **source)
{
	int ix,iz;
	float dx1,dz1;
	dx1=dt/dx;
	dz1=dt/dz;
	
	for(ix=0;ix<nx-1;ix++)
	for(iz=0;iz<nz-1;iz++)
	{
		vx[ix][iz]-=(p[ix+1][iz]-p[ix][iz])*dx1/dens[ix][iz];
		vz[ix][iz]-=(p[ix][iz+1]-p[ix][iz])*dz1/dens[ix][iz];
	}
}


float *ric(int nt,float dt,float fpeak)
{
	int it;
	float *wl,t,tmp1,tmp2;
	wl=(float *)malloc(sizeof(float)*nt);
	for(it=0;it<nt;it++)
	{
		t=it*dt-1./fpeak;
		tmp1=PI*fpeak*t;
		tmp2=tmp1*tmp1;
		wl[it]=(1.-2*tmp2)*exp(-tmp2);
	}
	return wl;
}

