#pragma once
// Feature level 11.0. Project in double precision on the CPU, rasterize in
// screen coordinates here to keep centimetre details at planetary distances.
namespace mars {
inline constexpr char shaders[]=R"HLSL(
cbuffer Scene : register(b0) {
    float2 screen;
    float scale, span;
    float cy, orbit, reference, baseY;
    uint layer;
    float reach;
    float2 padding;
    float4 front, rightAxis, upAxis, solar;
};
struct Rock { float4 shape, profile, surface, facets; };
struct Rect { float4 bounds, colour; };
StructuredBuffer<float2> edges : register(t0);
StructuredBuffer<Rock> rocks : register(t1);
StructuredBuffer<Rect> marks : register(t2);
struct Lighting { float4 gain; float2 deposit; float4 bedding; };
StructuredBuffer<Lighting> sunlight : register(t3);
Texture2D<float4> atlas : register(t4);
Texture2D<float4> climate : register(t5);
Texture2D<float> polar : register(t6);
SamplerState linearMap : register(s0);
struct Vertex {
    float4 pos : SV_POSITION;
    nointerpolation uint id : TEXCOORD0;
    nointerpolation float bedShift : TEXCOORD1;
};

Vertex vsMain(uint corner : SV_VertexID, uint id : SV_InstanceID) {
    float2 uv=float2(corner & 1,corner >> 1);
    float2 xy=uv*screen;
    float bedShift=0.;
    if(layer==1) {
        float4 r=rocks[id].shape;
        float2 ice=sunlight[clamp(int(r.x),0,int(screen.x)-1)].deposit;
        bedShift=ice.x+ice.y;
        r.y+=bedShift;
        float2 halfExtent=r.z*float2(.5,1.1);
        xy=lerp(floor(r.xy-halfExtent),ceil(r.xy+halfExtent),uv);
    } else if(layer==2) {
        float4 box=marks[id].bounds;
        xy=lerp(box.xy,box.zw,uv);
    }
    Vertex v;
    v.pos=float4(xy/screen*float2(2,-2)+float2(-1,1),0,1);
    v.id=id;
    v.bedShift=bedShift;
    return v;
}

float3 rgb(uint c) { return float3(c>>16,(c>>8)&255,c&255)/255.; }
float curve(float t) { return smoothstep(0.,1.,t); }
float3 atmosphere(float elevation) {
    float z=elevation/39000.;
    float3 low=lerp(rgb(0xb37357),rgb(0x885845),saturate(elevation/(span*.86)));
    float3 high=lerp(rgb(0xab694b),rgb(0x3e241e),curve(z*.53));
    high=lerp(high,rgb(0x080809),curve((z-.4)/1.9));
    return lerp(low,high,curve((span-18000.)/160000.));
}

float3 landscape(float2 p) {
    int x=int(p.x);
    float2 e=edges[x];
    float y=floor(p.y);
    float3 soil=lerp(rgb(0x80452f),rgb(0x8a4c34),saturate((y-baseY)/screen.y*.9*(1-orbit)));
    float covered=saturate(min(y+1.,e.y)-max(y,e.x));
    if(covered<1.) {
        float altitude=(baseY-p.y)/scale;
        if(span>18000.) {
            float2 d=p-float2(screen.x*.5,cy);
            altitude=max(0.,(length(d)-reference)/scale);
        }
        soil=lerp(atmosphere(altitude),soil,covered);
    }
    if(scale>2. && y>=ceil(e.x) && y<e.x+.19*scale) {
        int l=max(0,x-int(reach)), r=min(int(screen.x)-1,x+int(reach));
        float slope=(edges[l].x-edges[r].x)/max(1,r-l);
        float3 dust=lerp(rgb(0x9a4930),rgb(0xffbb78),saturate(.53+slope*.88));
        float3 earth=lerp(rgb(0x70382a),rgb(0xc96a40),saturate(.53+slope*.44));
        float depth=(p.y-e.x)/scale;
        float3 material=lerp(dust,earth,curve(depth/.018));
        soil=lerp(soil,material,curve((scale-2)/24.)*(1.-curve(depth/.19)));
    }
    return soil;
}

float4 stone(float2 p,Rock rock,float top,float cap) {
    float dx=p.x-rock.shape.x, width=rock.shape.z, h=rock.shape.w;
    float u=saturate(dx/width+.5);
    float baseline=rock.shape.y+rock.profile.x*dx;
    float peak=rock.profile.y, shoulder=rock.profile.z, bevel=rock.profile.w;
    float tilt=rock.surface.x, opacity=rock.surface.y, tone=rock.surface.z, chip=rock.surface.w;
    float ledge=rock.facets.x, foot=rock.facets.y, lean=rock.facets.z, cut=rock.facets.w;
    float rise=u<chip ? ledge*u/chip :
        u<peak ? ledge+(1.-ledge)*(u-chip)/(peak-chip) :
        u<shoulder ? 1.-(1.-bevel)*(u-peak)/(shoulder-peak) :
        bevel*(1.-u)/(1.-shoulder);
    float roof=baseline-h*(rise-.14);
    float bottom=baseline+h*(.15+.34*min(1.,min(u/foot,(1.-u)/.27)));
    float ridge=baseline-h*(.06+tilt*(1.-u)+.17*abs(u-peak));
    float v=(p.y-ridge)/h;
    float3 lit=lerp(rgb(0x925c45),rgb(0xf2a566),tone);
    float3 face=lerp(rgb(0x51332e),rgb(0xb35e39),tone);
    float3 dark=lerp(rgb(0x302023),rgb(0x793724),tone);
    float3 side=lerp(lit,face,.54);
    float3 colour=u>shoulder-lean*(1.-rise)-.18*v ? dark :
        u<chip+.36*v ? side : v<0 ? lit : v<cut*(u-peak) ? side : face;
    colour=lerp(colour,dark,.72*curve((p.y-baseline)/(.45*h)));
    float coverage=saturate(min(p.y+.5,bottom)-max(p.y-.5,roof));
    if(cap>0. && roof>=top && roof<top+cap) {
        float rim=min(.002*scale,top+cap-roof);
        colour=lerp(colour,rgb(0xc3c6c3),.58*saturate(min(p.y+.5,roof+rim)-max(p.y-.5,roof)));
    }
    return float4(colour,coverage*opacity);
}
float3 globe(float2 p) {
    float2 xy=(p-screen*.5)*float2(1,-1)/front.w;
    float zz=1.-dot(xy,xy);
    float3 space=rgb(0x030507);
    if(zz<=0) return space;
    float mu=sqrt(zz);
    float3 n=rightAxis.xyz*xy.x+upAxis.xyz*xy.y+front.xyz*mu;
    float lon=atan2(n.y,n.x);
    float lat=asin(clamp(n.z,-1.,1.));
    float4 mat=atlas.SampleLevel(linearMap,float2(lon,.0-2.*lat)/6.28318530718+float2(0,.5),0);
    float axial=max(.00001,length(n.xy));
    float3 east=float3(-n.y,n.x,0.)/axial;
    float3 north=float3(-n.z*n.xy/axial,axial);
    float light=dot(n,solar.xyz);
    float local=(light-mat.x*dot(east,solar.xyz)-mat.y*dot(north,solar.xyz))/sqrt(1.+dot(mat.xy,mat.xy));
    float direct=max(0.,local)*curve((light+.014)/.07);
    float dust=curve((light+.11)/.34);
    float power=sqrt((.63*direct+.37*direct/(mu+direct+.04)+.034*dust)*solar.w);
    float air=(1.-mu)*(1.-mu)*(1.-mu)*dust;
    float4 cell=climate.SampleLevel(linearMap,float2(lon,-2.*lat)/6.28318530718+float2(0,.5),0);
    float row=(1.57079632679-abs(lat))*229.183118052;
    if(row<84.) {
        float v=(clamp(row,.5,83.5)+(lat<0. ? 84. : 0.))/168.;
        float h=polar.SampleLevel(linearMap,float2(lon/6.28318530718,v),0);
        cell.x+=(1.-cell.x)*curve(h/.05);
        if(upAxis.w>.5 && h>0.) {
            // Sum seasonal and glacial thickness in metres before mapping.
            h+=cell.z<=.25 ? (exp(4.*cell.z*log(101.))-1.)/100000. :
               cell.z<=.5 ? .001*exp(4.*(cell.z-.25)*log(10000.)) :
               10.+600.*(exp(2.*(cell.z-.5)*log(7.65))-1.);
            float level=h<=.001 ? .25*log(1.+h*100000.)/log(101.) :
                        h<=10. ? .25+.25*log(max(.001,h)*1000.)/log(10000.) :
                        .5+.5*log(1.+(h-10.)/600.)/log(7.65);
            cell.z=saturate(level);
        }
    }
    if(rightAxis.w>.5) {
        float t=cell.z*4.;
        float3 c=t<1. ? lerp(rgb(0x122637),rgb(0x236377),t) :
                 t<2. ? lerp(rgb(0x236377),rgb(0x609786),t-1.) :
                 t<3. ? lerp(rgb(0x609786),rgb(0xdab275),t-2.) :
                        lerp(rgb(0xdab275),rgb(0xf5ebca),t-3.);
        return lerp(space,c*clamp(.97-.19*mat.x+.14*mat.y,.73,1.),saturate(zz*front.w*.5));
    }
    float cover=cell.y+(1.-cell.y)*cell.x;
    float frost=cover*clamp(.89+.25*(mat.z-.85)+.055*cell.y,.61,.985);
    float mist=cell.w*.1*dust;
    float base=mat.z*(1.-frost);
    float3 colour=float3(.015,.019,.026)+mist+power*(base*float3(.98,.594,.385)+frost*float3(.95,.93,.87))
                  +air*float3(.19,.145,.12);
    return lerp(space,saturate(colour),saturate(zz*front.w*.5));
}
float3 expose(float3 c,float4 light,float depth) {
    if(depth<0) {
        float k=light.w;
        return c*light.z*float3(1.015-.49*k,1.18+.13*k,1.28+.77*k)+(float3(1,3,6+32*k)+float3(5,9,17)*max(0.,1.-light.z*4.))/255.;
    }
    return c*lerp(light.x,light.y,saturate(depth))*float3(1,1.04,1.10)+float3(0,1,3)/255.;
}
uint mixBits(uint v) {
    v=(v^(v>>16))*0x7feb352du;
    v=(v^(v>>15))*0x846ca68bu;
    return v^(v>>16);
}
float band(float z,float width,float footprint) {
    if(footprint>=width) return .5;
    const float t=z/width;
    const int k=int(floor(t));
    const float f=t-float(k);
    const float a=float(mixBits(uint(k))&65535u)/65535.;
    const float b=float(mixBits(uint(k+1))&65535u)/65535.;
    return .5+(a+(b-a)*f*f*(3.-2.*f)-.5)*min(1.,2.-2.*footprint/width);
}
float3 bedding(float4 s,float d) {
    const float meters=d*s.y;
    if(s.z<=0.) return rgb(0x9ca6a8);
    const float z=s.x+meters*(1.+s.w);
    const float px=s.y;
    const float packet=band(z+378.,83.,px);
    const float bed=band(z-113.,17.,px);
    const float fine=band(z+81.,4.7,px);
    const float dust=band(z+10.,1.25,px);
    const float lamina=band(z,.23,px);
    const float crust=band(z+865.,36.,px);
    const float dirt=.025+.34*packet*packet+.47*bed*bed*bed*(.45+crust)+.22*crust*crust*crust+
                     .37*fine*fine*fine+.29*dust*dust*dust+.15*lamina*lamina;
    const float basal=min(1.,max(0.,1.-(s.z-meters)/55.));
    return lerp(rgb(0xc1ccce),rgb(0x684431),saturate(dirt+.32*basal*basal));
}
float4 psMain(Vertex v) : SV_TARGET {
    if(layer==3) return float4(globe(v.pos.xy),1.);
    if(layer==2) return marks[v.id].colour;
    int x=int(v.pos.x);
    float2 edge=edges[x];
    float2 cap=sunlight[x].deposit;
    if(layer==1) {
        float4 c=stone(v.pos.xy-float2(0.,v.bedShift),rocks[v.id],edge.x-v.bedShift,cap.x+cap.y);
        return float4(expose(c.rgb,sunlight[x].gain,0),c.a);
    }
    float d=floor(v.pos.y)-edge.x;
    float amount=saturate(min(1.,cap.x+cap.y-d)-max(0.,-d));
    float depth=v.pos.y>=edge.y ? -1. : (v.pos.y-edge.x)/clamp(scale*.025,1.8,10.);
    float dry=saturate(min(1.,cap.y-d)-max(0.,-d));
    float3 water=bedding(sunlight[x].bedding,d+.5-cap.y);
    float3 ice=lerp(water,rgb(0xe2ddd1),dry/max(.001,amount));
    float3 soil=lerp(landscape(v.pos.xy),ice,v.pos.y<edge.y ? amount : 0.);
    return float4(expose(soil,sunlight[x].gain,depth),1.);
}
)HLSL";
} // namespace mars
