// Decode only the two inspected data declarations. The EC2 Node version
// predates ES module support. Neither renderer nor any imports are run.
const fs = require('fs'), crypto = require('crypto'), vm = require('vm')
const decode = (id, checksum) => {
    const filename = '../discussion/astra-lab-meeting/build/' + id + '.mjs'
    const data = fs.readFileSync(filename,'utf8')
    if (crypto.createHash('sha256').update(data).digest('hex') !== checksum)
        throw Error('Inspect the new literal declaration first: ' + id)
    return vm.runInNewContext(data.replace('export default',';'),Object.create(null))
}
const first = decode('science','71f51d308949315832afda5cab070e3afd94f0da8a77cdf913e7bef430931c87')
const second = decode('interpretation','190e35260d668647a1db5c4457f5fbe88530b93e204acd3a48c4dff0c600c1ac')
process.stdout.write(JSON.stringify(first.concat(second),null,2)+'\n')
