let cells, centers, width, height, scale, west, north;
const dirs=[[-1,0],[1,0],[0,-1],[0,1],[-1,-1],[1,-1],[-1,1],[1,1]];
let costs,borders,shore;
function point(index){return {x:west+(index%width+.5)*scale,y:north+(Math.floor(index/width)+.5)*scale}}
function miles(a,b){return Geo.inverse(Geo.unproject(a.x,a.y),Geo.unproject(b.x,b.y)).distance/1609.344}
function neighbor(x,y){return y<0||y>=height?-1:y*width+(x+width)%width}
function search(request,sea,excluded){
 const {from,to,allowed}=request, target=centers[to];
 if(target==null)return null;
 const distance=new Float64Array(cells.length).fill(Infinity),prev=new Int32Array(cells.length).fill(-1);
 const heap=[];
 function push(node,cost){
  let i=heap.length;heap.push(null);
  while(i){const parent=(i-1)>>1;if(heap[parent][0]<=cost)break;heap[i]=heap[parent];i=parent}
  heap[i]=[cost,node];
 }
 function pop(){
  const first=heap[0],last=heap.pop();if(heap.length){let i=0;
   while(i*2+1<heap.length){let j=i*2+1;if(j+1<heap.length&&heap[j+1][0]<heap[j][0])j++;
    if(heap[j][0]>=last[0])break;heap[i]=heap[j];i=j}heap[i]=last}
  return first;
 }
 const pass=i=>i>=0 && !excluded.has(i) && (cells[i]===0?sea:cells[i]===from||cells[i]===to||allowed.includes(cells[i]));
   function leg(a,b,enteredTarget=false){
    const start=Geo.unproject(a.x,a.y),end=Geo.unproject(b.x,b.y),m=Geo.inverse(start,end);
    const curve=Geo.route(start,end,m);
    return checkCurve(curve,enteredTarget);
   }
   function checkCurve(curve,enteredTarget=false){
    const pieces=[];let reached=enteredTarget;
    for(let n=1;n<curve.length;n++){
     const p=curve[n-1],q=curve[n],len=miles(p,q);
     const count=Math.max(1,Math.ceil(Math.hypot(q.x-p.x,q.y-p.y)/(scale/5)));
     for(let h=0;h<count;h++){
      const t=(h+.5)/count,x=Math.floor((p.x+(q.x-p.x)*t-west)/scale);
      const y=Math.floor((p.y+(q.y-p.y)*t-north)/scale);
      const cell=neighbor((x%width+width)%width,y);
      if(!pass(cell))return null;
      const id=cells[cell];
      if(reached&&id!==to&&!allowed.includes(to))return null;
      if(id===to)reached=true;
      const last=pieces.at(-1);
      if(last?.id===id)last.miles+=len/count;else pieces.push({id,miles:len/count});
     }
    }
    return {curve,pieces,reached};
   }

 function along(a,b,fraction){
  const start=Geo.unproject(a.x,a.y),end=Geo.unproject(b.x,b.y);
  const arc=Geo.inverse(start,end);
  const p=Geo.direct(start,arc.azimuth,arc.distance*fraction);
  return Geo.project(p.lat,p.lon);
 }
 function isSea(p){
  const x=Math.floor((p.x-west)/scale),y=Math.floor((p.y-north)/scale);
  return cells[neighbor((x%width+width)%width,y)]===0;
 }
 function roundSeaTurns(waypoints){
  const route=[];
  let current=waypoints[0],entered=false;
  function append(result){route.push(result);entered=result.reached}
  for(let i=1;i<waypoints.length-1;i++){
   const corner=waypoints[i],next=waypoints[i+1];
   const inbound=miles(current,corner),outbound=miles(corner,next);
   let rounded=false;
   if(isSea(corner)&&inbound>0&&outbound>0){
    const radius=Math.min(180,inbound*.35,outbound*.35);
    for(const size of [radius,radius/2,radius/4]){
     const entry=along(corner,current,size/inbound),exit=along(corner,next,size/outbound);
     if(!isSea(entry)||!isSea(exit))continue;
     const approach=leg(current,entry,entered);
     if(!approach)continue;
     // Construct a tangent bend on the globe. Push its middle offshore
     // when cutting the corner would touch the coastline.
     const middle=along(entry,exit,.5);
     const count=Math.max(12,Math.ceil(size/4));
     const away=Geo.inverse(Geo.unproject(middle.x,middle.y),Geo.unproject(corner.x,corner.y));
     for(const clearance of [0,1,2,3]){
      const samples=[entry];
      for(let j=1;j<count;j++){
       const t=j/count;
       const p=along(along(entry,corner,t),along(corner,exit,t),t);
       const shifted=Geo.direct(Geo.unproject(p.x,p.y),away.azimuth,away.distance*clearance*16*t*t*(1-t)*(1-t));
       const q=Geo.project(shifted.lat,shifted.lon);
       q.x+=Math.round((samples.at(-1).x-q.x)/Geo.worldWidth)*Geo.worldWidth;
       samples.push(q);
      }
      exit.x+=Math.round((samples.at(-1).x-exit.x)/Geo.worldWidth)*Geo.worldWidth;
      samples.push(exit);
      const bend=checkCurve(samples,approach.reached);
      if(!bend||bend.pieces.some(piece=>piece.id!==0)||!leg(exit,next,bend.reached))continue;
      append(approach);append(bend);current=exit;rounded=true;break;
     }
     if(rounded)break;
    }
   }
   if(!rounded){
    const original=leg(current,corner,entered);
    if(!original)return null;
    append(original);current=corner;
   }
  }
  const last=leg(current,waypoints.at(-1),entered);
  if(!last)return null;
  append(last);return route;
 }
 function follow(stops){
   const points=[],parts=[],waypoints=[stops[0]],legs=[];let total=0,weighted=0,enteredTarget=false;
   for(let j=0;j<stops.length-1;){
    let k=stops.length-1,result=leg(stops[j],stops[k],enteredTarget);
    if(!result){
     // Find the furthest visible waypoint before the obstruction.
     let low=j,high=k;
     while(high-low>1){
      const mid=(low+high)>>1, trial=leg(stops[j],stops[mid],enteredTarget);
      if(trial){low=mid;result=trial}else high=mid;
     }
     k=low;
    }
    if(!result)return null;
    enteredTarget=result.reached;
    legs.push(result);waypoints.push(stops[k]);j=k;
   }
   const measuredLegs=sea&&waypoints.length>2?(roundSeaTurns(waypoints)||legs):legs;
   for(const result of measuredLegs){
    for(const p of result.curve){
     const x=west+((p.x-west)%Geo.worldWidth+Geo.worldWidth)%Geo.worldWidth;
     points.push({x,y:p.y});
    }
    for(const piece of result.pieces){
     const last=parts.at(-1);
     if(last?.id===piece.id)last.miles+=piece.miles;else parts.push(piece);
     total+=piece.miles;weighted+=piece.miles*(request.factors[piece.id]||1);
    }
   }
   return {points,parts,total,weighted,turns:Math.max(1,Math.ceil(weighted/1000))};
 }
 // Try the shortest border-to-center geodesic before searching the raster.
 const end=point(target);
 let nearest=null,shortest=Infinity;
 for(const p of borders[from]||[]){
  const d=miles(p,end);
  if(d<shortest){shortest=d;nearest=p}
 }
 if(nearest){
  const straightest=follow([nearest,end]);
  if(straightest)return straightest;
 }
 distance[target]=0;push(target,0);
 while(heap.length){
  const [cost,i]=pop();if(cost!==distance[i])continue;
  if(cells[i]===from){
   const steps=[];for(let j=i;j!==-1;j=prev[j])steps.push(j);
   // Replace staircase edges with the longest legal geodesic legs.
   const first=point(steps[0]),second=point(steps[1]);
   let dx=second.x-first.x;
   if(Math.abs(dx)>Geo.worldWidth/2)dx-=Math.sign(dx)*Geo.worldWidth;
   const stops=[{x:first.x+dx/2,y:(first.y+second.y)/2},...steps.slice(1).map(point)];
   const detour=follow(stops);
   if(detour)return detour;
   continue;
  }
  const x=i%width,y=Math.floor(i/width);
  for(let k=0;k<dirs.length;k++){
   const [dx,dy]=dirs[k],j=neighbor(x+dx,y+dy);
   if(!pass(j)||(!allowed.includes(to)&&cells[j]===to&&cells[i]!==to))continue;
   if(dx&&dy&&(!pass(neighbor(x+dx,y))||!pass(neighbor(x,y+dy))))continue;
   const next=cost+costs[y][k]*(cells[j]===from ? .5 : 1);
   if(next>=distance[j])continue;distance[j]=next;prev[j]=i;push(j,next);
  }
 }
 return null;
}
let Geo;
const geodesyReady=import('./geodesy.js').then(module=>{Geo=module.Geo});
self.onmessage=async({data})=>{
 await geodesyReady;
 if(data.cells){
  ({cells,centers,width,height,scale,west,north}=data);
  shore=data.shore||[];
  borders=[];
  for(let i=0;i<cells.length;i++){
   const id=cells[i];if(!id||id===255)continue;
   const x=i%width,y=Math.floor(i/width),p=point(i);
   for(const [dx,dy] of dirs.slice(0,4)){
    const j=neighbor(x+dx,y+dy);
    if(j<0||cells[j]===id)continue;
    (borders[id]??=[]).push({x:p.x+dx*scale/2,y:p.y+dy*scale/2});
   }
  }
  costs=Array.from({length:height},(_,y)=>dirs.map(([dx,dy])=>{
   const a=point(y*width);return miles(a,{x:a.x+dx*scale,y:a.y+dy*scale})
  }));return;
 }
 const excluded=new Set(data.excluded||[]);
 let route=search(data,false,excluded);
 if(!route&&data.ship){
  const permitted=new Set([...data.allowed,data.from,data.to]);
  for(const [cell,id] of shore)if(!permitted.has(id))excluded.add(cell);
  route=search(data,true,excluded);
 }
 postMessage({token:data.token,route:route||null});
};