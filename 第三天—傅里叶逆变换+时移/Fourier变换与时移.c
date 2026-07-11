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
void tshift(int flag,struct complex *ct0,struct complex *ct1,int nw,float dw,float t);

int main()
{
	//1.变量声明
	int nt,nx,it,ix,nt0,nw,iw;
	float dt,fpeak,dx,fx,sx,depth,vel,*rt,*rt1,**data,*t,df,dw,amp;
	char vfpar[100],vfout[100];
	FILE *fp;
	struct complex *ct,*ct1,*ct0;
	
	//2.读取参数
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
	
	printf("nt=%d,dt=%f,fpeak=%f\n",nt,dt,fpeak);
	
	//3.生成子波
	rt=ric(nt,dt,fpeak);
	
	//4.分配内存
	ct = (struct complex*)malloc(sizeof(struct complex) * nw);
	ct1 = (struct complex*)malloc(sizeof(struct complex) * nw);
	for(iw = 0; iw < nw; iw++) 
{
    ct[iw].r = ct[iw].i = 0.;
    ct1[iw].r = ct1[iw].i = 0.;
}
	
	rt1=(float *)malloc(sizeof(float)*nt);
	
	//5.Fourier变换
	dw=2.*PI*df;
	DFT(-1,rt,ct,nt,dt,nw,dw);
	
	fp=fopen("amp.txt","w");
	for(iw=0;iw<nw;iw++)
	{
		amp=sqrt(pow(ct[iw].r,2)+pow(ct[iw].i,2));
		fprintf(fp,"%f\t%f\n",iw*df,amp);
	}
	fclose(fp);


	
/*	//6.Fourier逆变换
	IDFT(1,ct,rt1,nt,dt,nw,dw);
	
	fp=fopen("ric1.txt","w");
	for(it=0;it<nt;it++)
	fprintf(fp,"%f\t%f\n",it*dt,rt1[it]);
	fclose(fp); 
*/	
	//7.时移 
	t=(float *)malloc(sizeof(float)*nx);
	caltime(t,nx,dx,fx,depth,vel,sx);
	
	fp=fopen(vfout,"wb");
	for(ix=0;ix<nx;ix++)
	{
		if(ix%10==0) printf("t[%d]=%f\n",ix,t[ix]);
		tshift(-1,ct,ct1,nw,dw,t[ix]);
		IDFT(1,ct1,rt1,nt,dt,nw,dw);
		fwrite(rt1,sizeof(float),nt,fp);
	}
	fclose(fp);
	return 0;
}

void tshift(int flag,struct complex *ct0,struct complex *ct1,int nw,float dw,float t)
{
	int iw;
	float wt;
	
	for(iw=0;iw<nw;iw++)
	{
		wt=iw*dw*t*flag;
		ct1[iw].r=ct0[iw].r*cos(wt)-ct0[iw].i*sin(wt);
		ct1[iw].i=ct0[iw].r*sin(wt)+ct0[iw].i*cos(wt);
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
 
void caltime(float *t,int nx,float dx,float fx,float depth,float vel,float sx)
{
	int ix;
	float gx,x;
	for(ix=0;ix<nx;ix++)
	{
		gx=fx+ix*dx;
		x=gx-sx;
		t[ix]=(sqrt(x*x+4*depth*depth))/vel;
	}
}

