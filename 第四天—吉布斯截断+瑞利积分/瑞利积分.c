#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#define PI 3.1415926

float *ric(int nt,float dt,float fpeak);
void caltime(float *t,int nx,float dx,float fx,float depth,float vel,float sx);

struct complex
{
	float r;
	float i;
};

void DFT(int flag,float *rt,struct complex *ct,int nt,float dt,int nw,float dw);
void *IDFT(int flag,struct complex *ct0,float *rt,int nt,float dt,int nw,float dw);
void rayleigh(int flag,struct complex *ct,struct complex **ct1,int nx,float dx,
int nw,float dw,float depth,float vel,float sx);

int main()
{
	int nt,nx,it,ix,nt0,nw,iw;
	float dt,fpeak,dx,fx,sx,depth,vel,*rt,*rt1,**data,*t,df,dw,amp;
	char vfpar[100],vfout[100];
	FILE *fp;
	struct complex *ct,**ct1,*ct0;
	
	printf("Please input the filename of parameters:");
	scanf("%s",vfpar);
	fp=fopen(vfpar,"r");
	fscanf(fp,"vfout=%s\n",vfout);
	fscanf(fp,"nt=%d\n",&nt);
	fscanf(fp,"dt=%f\n",&dt);
	fscanf(fp,"fpeak=%f\n",&fpeak);
	fscanf(fp,"nx=%d\n",&nx);
	fscanf(fp,"dx=%f\n",&dx);
	fscanf(fp,"fx=%f\n",&fx);
	fscanf(fp,"depth=%f\n",&depth);
	fscanf(fp,"vel=%f\n",&vel);
	fscanf(fp,"sx=%f\n",&sx);
	fscanf(fp,"nw=%d\n",&nw);
	fscanf(fp,"df=%f\n",&df);
	fclose(fp);
	
	printf("nt=%d,dt=%f,fpeak=%f,df=%f\n",nt,dt,fpeak,df);

	rt=ric(nt,dt,fpeak);
	
	ct = (struct complex*)malloc(sizeof(struct complex) * nw);
	
	dw=2.*PI*df;
	
	DFT(-1,rt,ct,nt,dt,nw,dw);
	
	ct1 = (struct complex **)malloc(sizeof(struct complex*) * nx);
	for(ix = 0; ix < nx; ix++) 
{
    ct1[ix]= (struct complex *)malloc(sizeof(struct complex) * nw);
	for(iw=0;iw<nw;iw++) ct1[ix][iw].r=ct1[ix][iw].i=0.;
}
	
	rayleigh(-1,ct,ct1,nx,dx,nw,dw,depth,vel,sx);
	
	rt1=(float *)malloc(sizeof(float)*nt);
	
	fp=fopen(vfout,"wb");
	for(ix=0;ix<nx;ix++)
	{
		if(ix%10==0) printf("ix=%d,nx=%d\n",ix,nx);
		IDFT(1,ct1[ix],rt1,nt,dt,nw,dw);
		fwrite(rt1,sizeof(float),nt,fp);
	}
	fclose(fp);

}



struct complex cmul(struct complex c1,struct complex c2)
{
	struct complex c;
	c.r=c1.r*c2.r-c1.i*c2.i;
	c.i=c1.r*c2.i+c1.i*c2.r;
	return c;
}

struct complex crmul(struct complex c1,float r)
{
	struct complex c;
	c.r=c1.r*r;
	c.i=c1.i*r;
	return c;
}

void rayleigh(int flag,struct complex *ct,struct complex **ct1,int nx,float dx,
int nw,float dw,float depth,float vel,float sx) 
{
	struct complex ctmp,ctmp1;
	int ix,iw;
	float gx,x,w,wt,L,t,cosa,tmp1,tmp;
	ctmp.r=cos(0.25*PI);
	ctmp.i=sin(0.25*PI);
	for(ix=0;ix<nx;ix++)
	{
		gx=ix*dx;
		x=gx-sx;
		L=sqrt(x*x+depth*depth);
		t=L/vel;
		cosa=depth/L;
		tmp1=cosa/sqrt(2.*PI*L);
		
		for(iw=0;iw<nw;iw++)
	{
		w=iw*dw;
		tmp=sqrt(w)*tmp1;
		wt=w*t*flag;
		ctmp1.r=cos(wt);
		ctmp1.i=sin(wt);
		ct1[ix][iw]=cmul(ct[iw],ctmp1);
		ct1[ix][iw]=cmul(ct1[ix][iw],ctmp);
		ct1[ix][iw]=crmul(ct1[ix][iw],tmp);
	}	
		
	}
}



void *IDFT(int flag,struct complex *ct0,float *rt,int nt,float dt,int nw,float dw)
{
	int it,iw;
	float w,t,wt;
	
	for(it=0;it<nt;it++)
	{
		rt[it]=0.;
		t=it*dt;
		for(iw=0;iw<nw;iw++)
		{
			w=iw*dw;
			wt=w*t*flag;
			rt[it]+=ct0[iw].r*cos(wt)-ct0[iw].i*sin(wt);
		}
		rt[it]*=2*dw*0.5/PI;
	}
}



void DFT(int flag,float *rt,struct complex *ct,int nt,float dt,int nw,float dw)
{
	int iw,it;
	float w,t,wt;
	
	printf("nt:%d,dt:%f,nw:%d,dw:%f\n",nt,dt,nw,dw);
	
	for(iw=0;iw<nw;iw++)
	{
		ct[iw].r=ct[iw].i=0.;
		w=iw*dw*flag;
		for(it=0;it<nt;it++)
		{
			t=it*dt;
			wt=w*t;
			ct[iw].r+=rt[it]*cos(wt);
			ct[iw].i+=rt[it]*sin(wt);
		}
		ct[iw].r*=dt;
		ct[iw].i*=dt;
	}
}


float *ric(int nt,float dt,float fpeak)
{
	int it;
	float t,tmp1,tmp2,*wl;
	wl=(float *)malloc(sizeof(float)*nt);
	for(it=0;it<nt;it++)
	{
		t=it*dt-1./fpeak;
		tmp1=PI*fpeak*t;
		tmp2=tmp1*tmp1;
		wl[it]=(1-2*tmp2)*exp(-tmp2);
	}
	return wl;
}

