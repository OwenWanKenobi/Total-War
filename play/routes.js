const Geo = (() => {
  const radians = Math.PI / 180;
  const degrees = 1 / radians;
  const major = 6378137;
  const flattening = 1 / 298.257223563;
  const minor = major * (1 - flattening);

  // Calibrated against the 141° W and 25° E meridian borders and the
  // 22° N parallel. The 49° N parallel and New Guinea cross-check the fit.
  const map = { width: 2592, height: 1728, x0: 1221.9844, y0: 1205.722, scale: 381.648568 };
  const worldWidth = 2 * Math.PI * map.scale;

  function wrap(angle) {
    return angle - 2 * Math.PI * Math.floor((angle + Math.PI) / (2 * Math.PI));
  }

  function unproject(x, y) {
    return {
      lat: Math.atan(Math.sinh((map.y0 - y) / map.scale)),
      lon: (x - map.x0) / map.scale
    };
  }

  function project(lat, lon) {
    return {
      x: map.x0 + map.scale * lon,
      y: map.y0 - map.scale * Math.asinh(Math.tan(lat))
    };
  }

  function series(cosSquaredAlpha) {
    const uSquared = cosSquaredAlpha * (major * major - minor * minor) / (minor * minor);
    return [
      1 + uSquared / 16384 * (4096 + uSquared * (-768 + uSquared * (320 - 175 * uSquared))),
      uSquared / 1024 * (256 + uSquared * (-128 + uSquared * (74 - 47 * uSquared)))
    ];
  }

  function correction(b, sinSigma, cosSigma, cosTwiceMidpoint) {
    const midSquared = cosTwiceMidpoint * cosTwiceMidpoint;
    return b * sinSigma * (cosTwiceMidpoint + b / 4 * (
      cosSigma * (2 * midSquared - 1) -
      b / 6 * cosTwiceMidpoint * (4 * sinSigma * sinSigma - 3) * (4 * midSquared - 3)
    ));
  }

  function direct(start, azimuth, distance) {
    const reducedLat = Math.atan((1 - flattening) * Math.tan(start.lat));
    const sinU = Math.sin(reducedLat);
    const cosU = Math.cos(reducedLat);
    const sinAzimuth = Math.sin(azimuth);
    const cosAzimuth = Math.cos(azimuth);
    const sigmaStart = Math.atan2(Math.tan(reducedLat), cosAzimuth);
    const sinAlpha = cosU * sinAzimuth;
    const cosSquaredAlpha = Math.max(0, 1 - sinAlpha * sinAlpha);
    const [a, b] = series(cosSquaredAlpha);
    const baseSigma = distance / (minor * a);
    let sigma = baseSigma;
    for (let i = 0; i < 12; i++) {
      const next = baseSigma + correction(
        b, Math.sin(sigma), Math.cos(sigma), Math.cos(2 * sigmaStart + sigma)
      );
      if (Math.abs(next - sigma) < 1e-13) {
        sigma = next;
        break;
      }
      sigma = next;
    }

    const sinSigma = Math.sin(sigma);
    const cosSigma = Math.cos(sigma);
    const cross = sinU * sinSigma - cosU * cosSigma * cosAzimuth;
    const lat = Math.atan2(
      sinU * cosSigma + cosU * sinSigma * cosAzimuth,
      (1 - flattening) * Math.hypot(sinAlpha, cross)
    );
    const lambda = Math.atan2(
      sinSigma * sinAzimuth,
      cosU * cosSigma - sinU * sinSigma * cosAzimuth
    );
    const midpoint = Math.cos(2 * sigmaStart + sigma);
    const c = flattening / 16 * cosSquaredAlpha * (4 + flattening * (4 - 3 * cosSquaredAlpha));
    const longitudeChange = lambda - (1 - c) * flattening * sinAlpha * (
      sigma + c * sinSigma * (midpoint + c * cosSigma * (2 * midpoint * midpoint - 1))
    );
    return { lat, lon: start.lon + longitudeChange };
  }

  function inverse(start, end) {
    const longitude = wrap(end.lon - start.lon);
    if (Math.abs(start.lat - end.lat) < 1e-14 && Math.abs(longitude) < 1e-14) {
      return { distance: 0, azimuth: 0 };
    }

    const u1 = Math.atan((1 - flattening) * Math.tan(start.lat));
    const u2 = Math.atan((1 - flattening) * Math.tan(end.lat));
    const sin1 = Math.sin(u1), cos1 = Math.cos(u1);
    const sin2 = Math.sin(u2), cos2 = Math.cos(u2);
    let lambda = longitude;

    for (let i = 0; i < 75; i++) {
      const sinLambda = Math.sin(lambda), cosLambda = Math.cos(lambda);
      const east = cos2 * sinLambda;
      const north = cos1 * sin2 - sin1 * cos2 * cosLambda;
      const sinSigma = Math.hypot(east, north);
      if (sinSigma < 1e-15) break;
      const cosSigma = sin1 * sin2 + cos1 * cos2 * cosLambda;
      const sigma = Math.atan2(sinSigma, cosSigma);
      const sinAlpha = cos1 * cos2 * sinLambda / sinSigma;
      const cosSquaredAlpha = Math.max(0, 1 - sinAlpha * sinAlpha);
      const midpoint = cosSquaredAlpha > 1e-15 ? cosSigma - 2 * sin1 * sin2 / cosSquaredAlpha : 0;
      const c = flattening / 16 * cosSquaredAlpha * (4 + flattening * (4 - 3 * cosSquaredAlpha));
      const next = longitude + (1 - c) * flattening * sinAlpha * (
        sigma + c * sinSigma * (midpoint + c * cosSigma * (2 * midpoint * midpoint - 1))
      );
      if (Math.abs(next - lambda) < 1e-12) {
        const [a, b] = series(cosSquaredAlpha);
        return {
          distance: minor * a * (sigma - correction(b, sinSigma, cosSigma, midpoint)),
          azimuth: Math.atan2(east, north)
        };
      }
      lambda = next;
    }
    return inverseNearAntipodes(start, end, longitude);
  }

  // Vincenty's inverse iteration can fail near opposite points. Solve the
  // stable direct calculation from several headings and keep the shortest fit.
  function inverseNearAntipodes(start, end, longitude) {
    const sin1 = Math.sin(start.lat), cos1 = Math.cos(start.lat);
    const sin2 = Math.sin(end.lat), cos2 = Math.cos(end.lat);
    const east = Math.sin(longitude) * cos2;
    const north = cos1 * sin2 - sin1 * cos2 * Math.cos(longitude);
    const angle = Math.atan2(Math.hypot(east, north), sin1 * sin2 + cos1 * cos2 * Math.cos(longitude));
    const initialDistance = angle * 6371008.8 / major;
    const headings = [Math.atan2(east, north)];
    for (let h = 0; h < 360; h += 15) headings.push(h * radians);

    function error(heading, distance) {
      const point = direct(start, heading, distance * major);
      return [point.lat - end.lat, wrap(point.lon - end.lon) * cos2];
    }

    let best = null;
    for (const heading of headings) {
      let azimuth = heading;
      let distance = initialDistance;
      for (let i = 0; i < 24; i++) {
        const [y, x] = error(azimuth, distance);
        const norm = Math.hypot(y, x);
        if (norm < 2e-11) {
          if (distance > 0 && (!best || distance * major < best.distance)) {
            best = { distance: distance * major, azimuth };
          }
          break;
        }

        const step = 1e-6;
        const [hy, hx] = error(azimuth + step, distance);
        const [dy, dx] = error(azimuth, distance + step);
        const determinant = (hy - y) * (dx - x) - (dy - y) * (hx - x);
        if (Math.abs(determinant) < 1e-22) break;
        const azimuthChange = step * ((dy - y) * x - (dx - x) * y) / determinant;
        const distanceChange = step * ((hx - x) * y - (hy - y) * x) / determinant;

        let damping = Math.min(1, 0.75 / Math.max(Math.abs(azimuthChange), Math.abs(distanceChange)));
        let improved = false;
        while (damping >= 1 / 128) {
          const nextAzimuth = azimuth + damping * azimuthChange;
          const nextDistance = distance + damping * distanceChange;
          if (Math.hypot(...error(nextAzimuth, nextDistance)) < norm) {
            azimuth = nextAzimuth;
            distance = nextDistance;
            improved = true;
            break;
          }
          damping /= 2;
        }
        if (!improved) break;
      }
    }
    return best;
  }

  function route(start, end, measurement) {
    if (measurement.distance === 0) return [];
    const count = Math.max(8, Math.ceil(measurement.distance / 65_000));
    const coordinates = [];
    let lastLongitude = start.lon;
    for (let i = 0; i <= count; i++) {
      const point = i === count ? end : direct(start, measurement.azimuth, i * measurement.distance / count);
      lastLongitude += wrap(point.lon - lastLongitude);
      coordinates.push(project(point.lat, lastLongitude));
    }
    return coordinates;
  }

  return { map, worldWidth, unproject, inverse, route };
})();

let cells, centers, width, height, scale, west, north;
const dirs=[[-1,0],[1,0],[0,-1],[0,1],[-1,-1],[1,-1],[-1,1],[1,1]];
let costs;
function point(index){return {x:west+(index%width+.5)*scale,y:north+(Math.floor(index/width)+.5)*scale}}
function miles(a,b){return Geo.inverse(Geo.unproject(a.x,a.y),Geo.unproject(b.x,b.y)).distance/1609.344}
function neighbor(x,y){return y<0||y>=height?-1:y*width+(x+width)%width}
function search(request,sea){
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
 const pass=i=>i>=0 && (cells[i]===0?sea:cells[i]===from||cells[i]===to||allowed.includes(cells[i]));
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
   const points=[],parts=[];let total=0,weighted=0,enteredTarget=false;
   function leg(a,b){
    const start=Geo.unproject(a.x,a.y),end=Geo.unproject(b.x,b.y),m=Geo.inverse(start,end);
    const curve=Geo.route(start,end,m);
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
   for(let j=0;j<stops.length-1;){
    let k=stops.length-1,result=leg(stops[j],stops[k]);
    while(!result&&k>j+1){k=j+Math.max(1,Math.floor((k-j)/2));result=leg(stops[j],stops[k])}
    if(!result)return null;
    enteredTarget=result.reached;
    for(const p of result.curve){
     const x=west+((p.x-west)%Geo.worldWidth+Geo.worldWidth)%Geo.worldWidth;
     points.push({x,y:p.y});
    }
    for(const piece of result.pieces){
     const last=parts.at(-1);
     if(last?.id===piece.id)last.miles+=piece.miles;else parts.push(piece);
     total+=piece.miles;weighted+=piece.miles*(request.factors[piece.id]||1);
    }
    j=k;
   }
   return {points,parts,total,weighted,turns:Math.max(1,Math.ceil(weighted/1000))};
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
onmessage=({data})=>{
 if(data.cells){
  ({cells,centers,width,height,scale,west,north}=data);
  costs=Array.from({length:height},(_,y)=>dirs.map(([dx,dy])=>{
   const a=point(y*width);return miles(a,{x:a.x+dx*scale,y:a.y+dy*scale})
  }));return;
 }
 const route=search(data,false)||(data.ship&&search(data,true));
 postMessage({token:data.token,route:route||null});
};