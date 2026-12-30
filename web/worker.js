// Serve the public files in the mandelbrot R2 bucket.
//
// Costs are bounded by design: R2 doesn't charge for bandwidth, each request reads R2 at most once,
// and past 100,000 requests a day the Workers free plan fails rather than costing money.  A bucket
// that is public without a worker has no such limit.

const PUBLIC = /^\/(numpy\/f-k([1-9]|1\d|2[0-7])\.npy|exp2-11mar(-[234])?\/log)$/
const README = 'https://github.com/girving/mandelbrot#readme'
const CORS = {'Access-Control-Allow-Origin': '*'}

function error(status, message, headers = {}) {
  return new Response(message + '\n', {status, headers: {...CORS, ...headers}})
}

export default {
  async fetch(request, env) {
    if (request.method !== 'GET' && request.method !== 'HEAD')
      return error(405, 'Method not allowed', {Allow: 'GET, HEAD'})
    const path = new URL(request.url).pathname
    if (path === '/') return Response.redirect(README, 302)
    if (!PUBLIC.test(path)) return error(404, 'Not found')
    const key = path.slice(1)

    // Ignoring Range is always allowed, so do that for the rare If-Range instead of checking it
    const ranged = request.method === 'GET' && request.headers.has('Range') && !request.headers.has('If-Range')
    let file
    try {
      file = request.method === 'HEAD' ? await env.FILES.head(key)
        : await env.FILES.get(key, {onlyIf: request.headers, ...(ranged && {range: request.headers})})
    } catch (e) {
      if (ranged && /range/i.test(e.message)) return error(416, 'Range not satisfiable')
      throw e
    }
    if (!file) return error(404, 'Not found')

    // R2 sends the whole file for a range starting past the end
    const start = ranged && /^bytes=(\d+)-/.exec(request.headers.get('Range'))
    if (start && +start[1] >= file.size)
      return error(416, 'Range not satisfiable', {'Content-Range': `bytes */${file.size}`})

    const headers = new Headers(CORS)
    headers.set('Content-Type', key.endsWith('.npy') ? 'application/octet-stream' : 'text/plain; charset=utf-8')
    headers.set('ETag', file.httpEtag)
    headers.set('Last-Modified', file.uploaded.toUTCString())
    headers.set('Accept-Ranges', 'bytes')
    headers.set('Cache-Control', 'public, max-age=86400')
    if (request.method === 'HEAD') {
      headers.set('Content-Length', String(file.size))
      return new Response(null, {headers})
    }
    if (!file.body) {  // A condition such as If-None-Match failed
      const cached = request.headers.has('If-None-Match') || request.headers.has('If-Modified-Since')
      return new Response(null, {status: cached ? 304 : 412, headers})
    }

    let status = 200, length = file.size
    if (ranged && file.range) {
      const {suffix} = file.range
      const offset = suffix === undefined ? file.range.offset ?? 0 : Math.max(0, file.size - suffix)
      length = suffix === undefined ? file.range.length ?? file.size - offset : file.size - offset
      if (length < file.size) {
        status = 206
        headers.set('Content-Range', `bytes ${offset}-${offset + length - 1}/${file.size}`)
      }
    }
    headers.set('Content-Length', String(length))
    return new Response(file.body, {status, headers})
  },
}
