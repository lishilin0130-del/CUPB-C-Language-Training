#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#define PI 3.1415926

float *ric(int nt,float dt,float fpeak);
void calp(float ***p,float ***vx,float ***vy,float ***vz,int nx,float dx,int ny,float dy,
int nz,float dz,float ***lmda,float dt,float ***source);
void calv(float ***p,float ***vx,float ***vy,float ***vz,int nx,float dx,int ny,float dy,
int nz,float dz,float ***dens,float dt,float ***source);
float ***alloc3float(int nx,int ny,int nz);

int main()
{
	char vfout[100],vfpar[100],filename[100];
	int nx,ny,nz,nt,ix,iy,iz,it,isx,isy,isz,igz,ntsnap;
	float dx,dy,dz,dt,fpeak,sx,sy,sdepth,gdepth,vtmp;
	float ***p,***vx,***vy,***vz,***dens,***vel,***lmda,***source,**record,*rt;
	FILE *fp,*fpout;
	
	printf("Please input the filename of parameters:");
	scanf("%s",vfpar);	
	
	fp=fopen(vfpar,"r");
	fscanf(fp,"vfout=%s\n",vfout);
	fscanf(fp,"nx=%d\n",&nx);
	fscanf(fp,"ny=%d\n",&ny);
	fscanf(fp,"nz=%d\n",&nz);
	fscanf(fp,"dx=%f\n",&dx);
	fscanf(fp,"dy=%f\n",&dy);
	fscanf(fp,"dz=%f\n",&dz);
	fscanf(fp,"nt=%d\n",&nt);
	fscanf(fp,"dt=%f\n",&dt);
	fscanf(fp,"fpeak=%f\n",&fpeak);
	fscanf(fp,"sx=%f\n",&sx);
	fscanf(fp,"sy=%f\n",&sy);
	fscanf(fp,"sdepth=%f\n",&sdepth);
	fscanf(fp,"gdepth=%f\n",&gdepth);
	fscanf(fp,"vtmp=%f\n",&vtmp);
	fscanf(fp,"ntsnap=%d\n",&ntsnap);	
	fclose(fp);	
	
	p=alloc3float(nx,ny,nz);
	vx=alloc3float(nx,ny,nz);
	vy=alloc3float(nx,ny,nz);
	vz=alloc3float(nx,ny,nz);
	dens=alloc3float(nx,ny,nz);
	vel=alloc3float(nx,ny,nz);
	lmda=alloc3float(nx,ny,nz);
	source=alloc3float(nx,ny,nz);
	
	record=(float **)malloc(sizeof(float *)*nx);
	for(ix=0;ix<nx;ix++)
	{
		record[ix]=(float *)malloc(sizeof(float)*nt);
		for(it=0;it<nt;it++) record[ix][it]=0.;
	}	

	for(ix=0;ix<nx;ix++)
	for(iy=0;iy<ny;iy++)
	for(iz=0;iz<nz;iz++)
	{
		if(iz<(int)(nz*0.7))
		{
			vel[ix][iy][iz]=2000.;
			dens[ix][iy][iz]=2.;
		}
		else
		{
			vel[ix][iy][iz]=2500.;
			dens[ix][iy][iz]=2.2;
		}
	}
	
	for(ix=0;ix<nx;ix++)
	for(iy=0;iy<ny;iy++)	
	for(iz=0;iz<nz;iz++)
	lmda[ix][iy][iz]=dens[ix][iy][iz]*vel[ix][iy][iz]*vel[ix][iy][iz];
	
	rt=ric(nt,dt,fpeak);
	isx=(int)(sx/dx+0.5);
	isy=(int)(sy/dy+0.5);
	isz=(int)(sdepth/dz+0.5);
	igz=(int)(gdepth/dz+0.5);
		
	for(it=0;it<nt;it++)
	{
		if(it%50==0) printf("it:%d,nt:%d\n",it,nt);
		source[isx][isy][isz]=rt[it];
	
		
		calp(p,vx,vy,vz,nx,dx,ny,dy,nz,dz,lmda,dt,source);
		calv(p,vx,vy,vz,nx,dx,ny,dy,nz,dz,dens,dt,source);
		
		for(ix=0;ix<nx;ix++)
		record[ix][it]=p[ix][isy][igz];
		
		if(it%ntsnap==0)
		{
			sprintf(filename,"p.%d.bin",it);
			fpout=fopen(filename,"wb");
			for(ix=0;ix<nx;ix++)
			fwrite(p[ix][isy],sizeof(float),nz,fpout);
			fclose(fpout);
		}
	}
	fpout=fopen(vfout,"wb");
	for(ix=0;ix<nx;ix++)
	fwrite(record[ix],sizeof(float),nt,fpout);	
	fclose(fpout);	
 
	return 0;
}

float ***alloc3float(int nx,int ny,int nz)
{
	float ***v;
	int ix,iy,iz;
	v=(float ***)malloc(sizeof(float **)*nx);
	for(ix=0;ix<nx;ix++)
	{
		v[ix]=(float **)malloc(sizeof(float *)*ny);
		for(iy=0;iy<ny;iy++)
		{
			v[ix][iy]=(float *)malloc(sizeof(float)*nz);
			for(iz=0;iz<nz;iz++) v[ix][iy][iz]=0.;
		}
	}
	return v;
}



void calp(float ***p,float ***vx,float ***vy,float ***vz,int nx,float dx,int ny,float dy,
int nz,float dz,float ***lmda,float dt,float ***source)
{
	int ix,iy,iz;
	float dx1,dy1,dz1;
	dx1=dt/dx;
	dy1=dt/dy;
	dz1=dt/dz;
	
	for(ix=1;ix<nx-1;ix++)
	for(iy=1;iy<ny-1;iy++)
	for(iz=1;iz<nz-1;iz++)
	{
		p[ix][iy][iz]-=lmda[ix][iy][iz]*((vx[ix][iy][iz]-vx[ix-1][iy][iz])*dx1+
		(vy[ix][iy][iz]-vy[ix][iy-1][iz])*dy1+
		((vz[ix][iy][iz]-vz[ix][iy][iz-1])*dz1))+source[ix][iy][iz]*dt;
	}
}

void calv(float ***p,float ***vx,float ***vy,float ***vz,int nx,float dx,int ny,float dy,
int nz,float dz,float ***dens,float dt,float ***source)
{
	int ix,iy,iz;
	float dx1,dy1,dz1;
	dx1=dt/dx;
	dy1=dt/dy;
	dz1=dt/dz;
	
	for(ix=1;ix<nx-1;ix++)
	for(iy=1;iy<ny-1;iy++)
	for(iz=1;iz<nz-1;iz++)
	{
		vx[ix][iy][iz]-=(p[ix+1][iy][iz]-p[ix][iy][iz])*dx1/dens[ix][iy][iz];
		vy[ix][iy][iz]-=(p[ix][iy+1][iz]-p[ix][iy][iz])*dy1/dens[ix][iy][iz];
		vz[ix][iy][iz]-=(p[ix][iy][iz+1]-p[ix][iy][iz])*dz1/dens[ix][iy][iz];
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

