#include "continuity/files.hpp"
#include "model/config.hpp"
#include <atomic>
#include <cerrno>
#include <chrono>
#include <fcntl.h>
#include <fstream>
#include <stdexcept>
#include <system_error>
#include <unistd.h>

namespace thermal {
namespace {
std::atomic<unsigned> counter{0};
[[noreturn]] void fail(const char* operation) {
    throw std::system_error(errno, std::generic_category(), operation);
}

class Staging {
public:
    explicit Staging(const std::filesystem::path& directory) {
        const auto now = std::chrono::steady_clock::now().time_since_epoch().count();
        file_ = directory / (".thermal-" + std::to_string(getpid()) + "-" +
            std::to_string(now) + "-" + std::to_string(counter++));
        fd_ = ::open(file_.c_str(), O_WRONLY | O_CREAT | O_EXCL | O_CLOEXEC, 0600);
        if (fd_ < 0) fail("open temporary evidence");
    }
    Staging(const Staging&) = delete;
    Staging& operator=(const Staging&) = delete;
    ~Staging() {
        if (fd_ >= 0) ::close(fd_);
        ::unlink(file_.c_str());
    }
    void fill(const std::string& bytes) const {
        std::size_t offset = 0;
        while (offset < bytes.size()) {
            const auto written = ::write(fd_, bytes.data() + offset, bytes.size() - offset);
            if (written == -1 && errno == EINTR) continue;
            if (written < 0) fail("write evidence");
            if (written == 0) throw std::runtime_error("zero-byte evidence write");
            offset += static_cast<std::size_t>(written);
        }
        if (::fsync(fd_) != 0) fail("sync evidence");
    }
    bool commit(const std::filesystem::path& target) const {
        if (::link(file_.c_str(), target.c_str()) == 0) return true;
        if (errno == EEXIST) return false;
        fail("publish evidence");
    }
private:
    std::filesystem::path file_;
    int fd_ = -1;
};
void sync_parent(const std::filesystem::path& directory) {
    const int fd = ::open(directory.c_str(), O_RDONLY | O_DIRECTORY | O_CLOEXEC);
    if (fd < 0) fail("open evidence directory");
    const int result = ::fsync(fd);
    const int previous = errno;
    ::close(fd);
    if (result != 0) {
        errno = previous;
        fail("sync evidence directory");
    }
}
}

std::string read_file(const std::filesystem::path& path, std::size_t limit) {
    if (std::filesystem::is_symlink(path) || !std::filesystem::is_regular_file(path)) {
        throw std::runtime_error("expected an ordinary evidence file: " + path.string());
    }
    const auto length = std::filesystem::file_size(path);
    if (length > limit) throw std::runtime_error("evidence file exceeds byte limit");
    std::ifstream in(path, std::ios::binary);
    std::string bytes(static_cast<std::size_t>(length), '\0');
    if (!in.read(bytes.data(), static_cast<std::streamsize>(length)) || in.peek() != EOF) {
        throw std::runtime_error("evidence changed while reading");
    }
    return bytes;
}

void write_once(const std::filesystem::path& target, const std::string& bytes) {
    const auto directory = target.has_parent_path() ? target.parent_path() : std::filesystem::path(".");
    Staging staging(directory);
    staging.fill(bytes);
    if (!staging.commit(target) && read_file(target, bytes.size()) != bytes) {
        throw std::runtime_error("evidence path already contains a different result");
    }
    sync_parent(directory);
}

std::string envelope(const std::string& kind, const std::string& body) {
    return kind + " 1 " + hex_fingerprint(fingerprint(body)) + "\n" + body;
}

std::string open_envelope(const std::string& content, const std::string& kind) {
    const auto next = content.find('\n');
    if (next == std::string::npos || next > 80) throw std::runtime_error("missing evidence header");
    const auto prefix = content.substr(0, next);
    const auto body = content.substr(next + 1);
    const auto expected = kind + " 1 " + hex_fingerprint(fingerprint(body));
    if (prefix != expected) throw std::runtime_error("evidence type, version or checksum mismatch");
    return body;
}
}
