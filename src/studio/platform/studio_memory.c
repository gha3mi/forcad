#include <stdint.h>

#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#include <windows.h>
#elif defined(__APPLE__)
#include <mach/mach.h>
#elif defined(__linux__)
#include <stdio.h>
#include <string.h>

/* Avoid scanf's C23 symbols: Pixi's C compiler and Fortran linker can
 * target different glibc versions. Linux exposes decimal values here. */
static int64_t parse_memory_amount(const char *text, const char *unit)
{
    while (*text == ' ' || *text == '\t') ++text;
    if (*text < '0' || *text > '9') return -1;

    int64_t amount = 0;
    do {
        int digit = *text++ - '0';
        if (amount > (INT64_MAX - digit) / 10) return -1;
        amount = 10 * amount + digit;
    } while (*text >= '0' && *text <= '9');

    while (*text == ' ' || *text == '\t') ++text;
    if (unit) {
        size_t length = strlen(unit);
        if (strncmp(text, unit, length) != 0) return -1;
        text += length;
    }
    while (*text == ' ' || *text == '\t' || *text == '\r' || *text == '\n') ++text;
    return *text == '\0' ? amount : -1;
}

static int64_t memory_quantity(const char *group, const char *field)
{
    char path[8192];
    int length = snprintf(path, sizeof path, "/sys/fs/cgroup%s/%s", group, field);
    if (length < 0 || (size_t)length >= sizeof path) return -1;
    FILE *input = fopen(path, "r");
    if (!input) return -1;
    char line[128];
    int64_t amount = fgets(line, sizeof line, input) ? parse_memory_amount(line, NULL) : -1;
    fclose(input);
    return amount;
}

static int64_t linux_available_memory(void)
{
    char line[4096];
    int64_t bytes = -1;
    FILE *input = fopen("/proc/meminfo", "r");
    if (!input) return -1;
    while (fgets(line, sizeof line, input)) {
        static const char key[] = "MemAvailable:";
        if (strncmp(line, key, sizeof key - 1) != 0) continue;
        int64_t kib = parse_memory_amount(line + sizeof key - 1, "kB");
        if (kib >= 0 && kib <= INT64_MAX / 1024) {
            bytes = kib * 1024;
            break;
        }
    }
    fclose(input);

    input = fopen("/proc/self/cgroup", "r");
    if (!input) return bytes;
    while (fgets(line, sizeof line, input)) {
        if (strncmp(line, "0::", 3) != 0) continue;
        char *group = line + 3;
        group[strcspn(group, "\r\n")] = '\0';
        for (;;) {
            int64_t limit = memory_quantity(group, "memory.max");
            if (limit >= 0) {
                int64_t used = memory_quantity(group, "memory.current");
                if (used >= 0) {
                    int64_t remaining = limit > used ? limit - used : 0;
                    if (bytes < 0) bytes = INT64_C(1024) * 1024 * 1024;
                    if (remaining < bytes) bytes = remaining;
                }
            }
            char *slash = strrchr(group, '/');
            if (!slash) break;
            *slash = '\0';
        }
        break;
    }
    fclose(input);
    return bytes;
}
#endif

int64_t studio_available_memory(void)
{
#ifdef _WIN32
    MEMORYSTATUSEX status = {0};
    status.dwLength = sizeof status;
    if (!GlobalMemoryStatusEx(&status)) return -1;
    return (int64_t)(status.ullAvailPhys < status.ullAvailPageFile ? status.ullAvailPhys : status.ullAvailPageFile);
#elif defined(__APPLE__)
    vm_statistics64_data_t stats;
    vm_size_t page_size;
    mach_msg_type_number_t count = HOST_VM_INFO64_COUNT;
    mach_port_t host = mach_host_self();
    kern_return_t result = host_page_size(host, &page_size);
    if (result == KERN_SUCCESS)
        result = host_statistics64(host, HOST_VM_INFO64, (host_info64_t)&stats, &count);
    mach_port_deallocate(mach_task_self(), host);
    if (result != KERN_SUCCESS) return -1;
    return ((int64_t)stats.free_count + stats.inactive_count) * page_size;
#elif defined(__linux__)
    return linux_available_memory();
#else
    return -1;
#endif
}
