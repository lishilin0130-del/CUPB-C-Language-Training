#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#define PI 3.1415936

void calp(float **p,float **vx,float **vz,float **lmda,
			int nx,int nz,float dx,float dz,float dt,float **source);
void calv(float **p,float **vx,float **vz,float **dens,
          int nx,int nz,float dx,float dz,float dt);
float *ric(int nt,float dt,float fpeak);          
          
          
int main()
{
	int nx,nz,nt,ix,iz,it,ix0,iz0,vflag;
	float **p,**vx,**vz,**dens,**vel,**lmda,**source,**record;
	char vfpar[100],velfile[100],filename[100];
	FILE *fp,*fpout;
	float dx,dz,dt,fpeak,vtmp,sx,sdepth,*rt;
	
	printf("Please input the filename of parameters:");	
	scanf("%s",vfpar);
	
	fp=fopen(vfpar,"r");
	fscanf(fp,"nx=%d\n",&nx);
	fscanf(fp,"nz=%d\n",&nz);
	fscanf(fp,"dx=%f\n",&dx);
	fscanf(fp,"dz=%f\n",&dz);
	fscanf(fp,"nt=%d\n",&nt);
	fscanf(fp,"dt=%f\n",&dt);
	fscanf(fp,"fpeak=%f\n",&fpeak);
	fscanf(fp,"vflag=%d\n",&vflag);
	fscanf(fp,"velfile=%s\n",velfile);
	fscanf(fp,"vtmp=%f\n",&vtmp);
	fscanf(fp,"sx=%f\n",&sx);
	fscanf(fp,"sdepth=%f\n",&sdepth);
	fclose(fp);
	
	p=(float **)malloc(sizeof(float *)*nx);
	vx=(float **)malloc(sizeof(float *)*nx);
	vz=(float **)malloc(sizeof(float *)*nx);
	dens=(float **)malloc(sizeof(float *)*nx);
	vel=(float **)malloc(sizeof(float *)*nx);
	lmda=(float **)malloc(sizeof(float *)*nx);
	source=(float **)malloc(sizeof(float *)*nx);
	record=(float **)malloc(sizeof(float *)*nx);
	
	for(ix=0;ix<nx;ix++)
	{
		p[ix]=(float *)malloc(sizeof(float)*nz);
		vx[ix]=(float *)malloc(sizeof(float)*nz);
		vz[ix]=(float *)malloc(sizeof(float)*nz);
		dens[ix]=(float *)malloc(sizeof(float)*nz);
		vel[ix]=(float *)malloc(sizeof(float)*nz);
		lmda[ix]=(float *)malloc(sizeof(float)*nz);
		source[ix]=(float *)malloc(sizeof(float)*nz);
		record[ix]=(float *)malloc(sizeof(float)*nt);
		
		for(iz=0;iz<nz;iz++)
		{
			p[ix][iz]=vx[ix][iz]=vz[ix][iz]=dens[ix][iz]
			=vel[ix][iz]=lmda[ix][iz]=source[ix][iz]=0.;
		}
	}
	
	rt=ric(nt,dt,fpeak);
//均匀模型	
	if(vflag==1)
	{
		fp=fopen(velfile,"rb");
		for(ix=0;ix<nx;ix++)
			fread(vel[ix],sizeof(float),nz,fp);
		fclose(fp);
	}
/*	else
	{
		for(ix=0;ix<nx;ix++)
			for(iz=0;iz<nz;iz++)
				vel[ix][iz]=vtmp;	
	}
*/	
//不均匀（观察反射波）
	else
	{
		for(ix=0;ix<nx;ix++)
		{
			for(iz=0;iz<(int)(nz*0.8);iz++)
			{
				vel[ix][iz]=vtmp;
			}
			
			for(iz=(int)(nz*0.8);iz<nz;iz++)
			{
				vel[ix][iz]=vtmp*1.5;
			}	
		}
			
	}	

	for(ix=0;ix<nx;ix++)
		for(iz=0;iz<nz;iz++)
			dens[ix][iz]=2.5;

	for(ix=0;ix<nx;ix++)
		for(iz=0;iz<nz;iz++)
			lmda[ix][iz]=dens[ix][iz]*vel[ix][iz]*vel[ix][iz];
			
	ix0=(int)(sx/dx+0.5);
	iz0=(int)(sdepth/dz+0.5);
	
	for(it=0;it<nt;it++)
	{
		if(it%100==0)
			printf("it=%d,nt=%d\n",it,nt);
			
		source[ix0][iz0]=rt[it];
		
		calp(p,vx,vz,lmda,nx,nz,dx,dz,dt,source);
		calv(p,vx,vz,dens,nx,nz,dx,dz,dt);
		
		if(it%200==0)
		{
			sprintf(filename,"p.%d.bin",it);
			fpout=fopen(filename,"wb");
			for(ix=0;ix<nx;ix++)
		fwrite(p[ix],sizeof(float),nz,fpout);
		fclose(fpout);

		}
		for(ix=0;ix<nx;ix++)
		record[ix][it]=p[ix][iz0];		
	}	
	
	fpout=fopen("data.bin","wb");
	
	for(ix=0;ix<nx;ix++)
	fwrite(record[ix],sizeof(float),nt,fpout);
	fclose(fpout);		
}

void calp(float **p,float **vx,float **vz,float **lmda,
			int nx,int nz,float dx,float dz,float dt,float **source)
{
	int ix,iz;
	float dx1,dz1;
	
	dx1=dt/dx;
	dz1=dt/dz;
	
	for(ix=1;ix<nx-1;ix++)
	{
		for(iz=1;iz<nz-1;iz++)
		{
			p[ix][iz]-=lmda[ix][iz]*((vx[ix][iz]-vx[ix-1][iz])*dx1
						+(vz[ix][iz]-vz[ix][iz-1])*dz1);
			p[ix][iz]+=source[ix][iz];
		}
	}
}

void calv(float **p,float **vx,float **vz,float **dens,
          int nx,int nz,float dx,float dz,float dt)	 
{
	int ix,iz;
    float dx1,dz1;

    dx1=dt/dx;
    dz1=dt/dz;
    
    for(ix=1;ix<nx-1;ix++)
	{
		for(iz=1;iz<nz-1;iz++)
		{
			vx[ix][iz]-=(p[ix+1][iz]-p[ix][iz])*dx1/dens[ix][iz];
			vz[ix][iz]-=(p[ix][iz+1]-p[ix][iz])*dz1/dens[ix][iz];	
		}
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
		tmp1=t*PI*fpeak;
		tmp2=tmp1*tmp1;
		wl[it]=(1.-2.*tmp2)*exp(-tmp2);
	}
	return wl;
}

