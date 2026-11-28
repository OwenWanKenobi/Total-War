export const Geo = (() => {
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

  return { map, worldWidth, unproject, inverse, route, direct, project };
})();

