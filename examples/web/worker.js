// Load once in the worker and reuse the instance for later requests.
// Send analysis errors back to the page as text.
import {solve} from '../../crates/aich-fea-wasm/index.js'

onmessage = ({data}) => {
  try {
    postMessage(solve(data))
  } catch (error) {
    postMessage({error: error.message})
  }
}
