#ifndef PARALLEL_H
#define PARALLEL_H 1

#include <thread>
#include <vector>

using namespace std;

// calls function(i) for every i in [0, count) using up to <threads> threads
// the range is split into contiguous blocks, one per thread; the function must only modify data belonging to element i,
// so that the result does not depend on the number of threads
template <class F> void parallel_for(const size_t count, const unsigned int threads, F function) {
	const size_t min_items_per_thread = 1000; // starting threads for tiny workloads costs more than it saves
	size_t thread_count = threads;
	if (thread_count > count / min_items_per_thread)
		thread_count = count / min_items_per_thread;
	if (thread_count <= 1) {
		for (size_t i = 0; i < count; ++i)
			function(i);
		return;
	}
	vector<thread> workers;
	workers.reserve(thread_count);
	for (size_t t = 0; t < thread_count; ++t) {
		const size_t from = count * t / thread_count;
		const size_t to = count * (t + 1) / thread_count;
		workers.push_back(thread([&function, from, to]() {
			for (size_t i = from; i < to; ++i)
				function(i);
		}));
	}
	for (auto worker = workers.begin(); worker != workers.end(); ++worker)
		worker->join();
}

#endif /* PARALLEL_H */
